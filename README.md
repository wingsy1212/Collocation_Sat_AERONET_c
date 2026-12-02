# Satellite L2 aerosol / AERONET collocation

Code: https://github.com/wingsy1212/Collocation_Sat_AERONET_c. The AERONET time-based database it
reads is built and updated by https://github.com/wingsy1212/AERONET_timebased.
Deploying on another server (data to copy, software, Claude Code materials): `docs/DEPLOYMENT.md`.

One C program for every sensor. Variables are referenced **by name** (`group/variable`), so
no netCDF variable IDs, no `get_varids`, and no hand-computed column numbers.

```
sensors/<sensor>.yaml  --run_collocation.py-->  <sensor>_<surface>.plan  --collocate-->  rows (.data)
                                                                          collocate --header --> .header
```

| file | role |
|---|---|
| `src/collocate.c` | collocation (replaces `viirs_aeronet_{land,ocean}v10*.c`, `*_pace.c`, `*_fordb.c`) |
| `src/granule.c` | reads a variable by name from netCDF or HDF4 (`HAVE_HDF4`) |
| `src/aeronet.c` | AERONET time-window averaging (moved unchanged from the old code) |
| `src/tauf_tauc.c` | eta / fine AE (unchanged) |
| `run_collocation.py` | checks a sensor YAML against a granule, writes plan + header, runs a date range, then averages |
| `average.py` | per-site/granule average of the collocated cells (replaces `average_databasev6.pl`) |
| `sensors/*.yaml` | one file per sensor: file pattern, lat/lon, variables, land/ocean settings |
| `tools/compare_reference.py` | site-by-site and overall comparison with an older collocation file (density plots, N, RMSE, slope, % in EE, bias) |
| `jobs/*.slurm` | example batch jobs (full year MODIS land) |
| `tests/` | end-to-end check (`run_tests.sh`), independent validators (`check_output.py`, `check_average.py`) |

## Build (chip, on a compute node)
```
module load netCDF/4.9.2-gompi-2023b HDF/4.2.16-2-GCCcore-13.2.0   # HDF only needed for HDF4 granules
make clean; make
```

## Use
```
# check a config against one granule; prints the plan, writes plan + header to ./plans
python run_collocation.py plan --sensor pace_oci_uaa --sample <granule.nc>

# collocate a date range (YYYY-JJJ, inclusive)
python run_collocation.py run --sensor pace_oci_uaa --start 2025-150 --end 2025-160 \
    --out <dir> --workers 8
```
How the run is organised: each granule is collocated into its own file,
`<out>/granules/<surface>/<YYYYJJJ>/<granule>.data`. A granule with no match gets an empty file;
a failed one gets `<granule>.err` instead. Rerunning the same command redoes only failed or
missing granules (`--redo` redoes all of them), and `gather` recombines the files without
collocating.

Output per surface:
- `monthly/<sensor>_<surface>_<YYYYMM>.data`: pixel level, one file per month. The first line is
  a header with the column names, separated by spaces. The file holds every collocated cell of
  the month, in granule time order, built from all per-granule files of that month in `<out>`,
  so a month filled by several runs is complete. `--no-monthly` skips these files.
- `<sensor>_<surface>_<start>_<end>.data`: one row per collocated cell, with `<sensor>_<surface>.header`
  and `.data.error`
- `<...>.avg`: one row per site and granule (see "Average step"), with `.avg.header`, plus
  `.avg.std` / `.avg.std.header` (standard deviation and number of values of each satellite column)

`--no-average` skips the average step. To average an existing `.data` file again with other filters:
```
python run_collocation.py average --sensor pace_oci_uaa --surface ocean --data <file.data> --qa 0,1 --max-km 15
```
AERONET files are found as `<aeronet-dir>/YYYYMM/YYYY_MM_DD_level*`. The default directory is
`/umbc/rs/pi_zzbatmos/common/Data/AERONET/AOD20_timebased`, the rebuilt level 2.0 database
(2000 to the latest level 2.0 data, updated monthly; see "AERONET data pipeline").

The old files (`Timebased_AERONET`: 2008 IDL era, 2025 Python era) are still there; use
`--aeronet-dir` to collocate with them. A day without an AERONET file is skipped with a message.

The AERONET reader maps columns **by the header line** when the file has one. The current
files have a header and an extra `Empty_Col` between `AOD_380nm` and `AOD_340nm`; the old
fixed-position reader shifted every later column by one on these files (its `AOD_340nm` was
the empty column, its `AOD_554nm` was really 340 nm, and so on, and `Total_AE` was lost).
Header-less files from older years are still read by position.

## Average step
`average.py` groups the cell rows by site and granule. It keeps the cells that pass these filters, then averages each column with fill values ignored.

| YAML key | effect | Perl option it replaces |
|---|---|---|
| `qa_codes` | keep `L_O_QA` in the list | `--QA_codes` |
| `ls_codes` | keep `L_S_FLAG` in the list | `--LS_codes` |
| `max_km` (or `max_deg`) | cell-site distance limit | `--latlon_km_diff` in metres (or `--latlon_deg_diff`) |
| `circular` | columns averaged as angles (azimuths) | - |
| `mode` | flag columns: most frequent value instead of a mean | - |
| `site_names` | AERONET `id, name` list; adds the `site_name` column | `--site_id_file` |

`qa_codes` and `ls_codes` are set per surface (`surfaces.<s>.average`). The other keys sit in the top-level `average:` block.
`run`/`average` options `--qa`, `--ls`, `--max-km` and `--max-deg` override the YAML.

QA conventions differ by sensor:

| sensor | ocean keeps | land keeps |
|---|---|---|
| PACE UAA (QA scale flipped) | 0, 1, 2 | 0 (land QA is always 0) |
| MODIS / VIIRS (3 = best) | 1, 2, 3 | 3 |

`.avg` has the same layout as the Perl output: all columns averaged, `site_name`, `n_used`, `n_latlon`, `n_qa`.
- `n_latlon`: cells that pass the land/sea and distance filters.
- `n_qa`: cells that pass the land/sea and QA filters.

Differences from `average_databasev6.pl`:
- **Fill values.** Perl reset a column's running sum at every fill value, so the mean used only the values after the last fill. If the last cell was a fill, Perl returned -9999 for the whole site. Here fills are just skipped.
- **Angles and flags.** Azimuths use a circular mean, and flag columns use the most frequent value.
- **Unknown sites.** An unknown site ID gives `unknown` in `site_name`; Perl printed nothing, which shifted the count columns.
- **Order.** Output is sorted by time and site.

`tests/check_average.py` runs the Perl script with the same filters. All columns agree, except where a group mixes fill and valid values.

## Two modes: research and systematic
**Research.** `run_collocation.py run` collocates a chosen period, with any AERONET input
(`--aeronet-dir`) and satellite data (`--data-root`, `--day-glob`, e.g. a test version), into its
own `--out`. It writes per-granule files, the combined `.data` and `.avg` for the period, and
monthly pixel files.

**Systematic (permanent products).** `systematic_update.py --server servers/<server>.yaml` keeps
the products listed in the server config up to date after each AERONET update:
- it collocates new granules, and recollocates the granules of every day whose AERONET file
  changed (from the AERONET runs' `changes.csv`);
- it then rebuilds only the touched `monthly/<SENSOR>_<surface>_<YYYYMM>.data` (pixel level,
  with a header) and `yearly/<SENSOR>_<surface>_<YYYY>.avg` (per site/granule, old layout).

`state.json` records the applied AERONET runs, the criteria and the months still to rebuild, so
an interrupted run is completed by the next one. A lock prevents overlapping runs. `--dry-run`
reports the work only. `--rebuild` starts a product again from nothing.

**Criteria** (time window, distance filter) come from named presets in `config/criteria.yaml`:
`leo` (27.5 km, ±30 min) is the default for low-earth-orbit products, and `geo` (20 km, ±15 min)
is used for anything compared with a geostationary sensor. A product keeps its preset for its
whole life; a GEO comparison of a LEO sensor is a separate product. Research runs choose
`--criteria`, or override with `--gap` / `--max-km`.

**Server configs** (`servers/*.yaml`) hold everything server-specific: the AERONET database
location, the output root, and the products, each with its sensor YAML, preset, data root,
first date and optional `day_glob`. `chip.yaml` is set up; `windhoek.yaml`, `sips.yaml` and
`triton.yaml` are templates to fill in. Scheduling:
- `jobs/systematic_update.slurm` for SLURM servers;
- `servers/cron.example` for plain cron (windhoek), which runs the AERONET update and then the
  systematic update.

A granule uses the AERONET file of its own day, so AERONET records across midnight are not
combined (the same as the old code).

## AERONET data pipeline
The AERONET database (download, audit, daily time-based files) is its own package, kept in git:
`../aeronet_timebased` (https://github.com/wingsy1212/AERONET_timebased, see its README). On chip the data are under
`/umbc/rs/pi_zzbatmos/common/Data/AERONET/` (`AOD20_timebased/` is this package's default
`--aeronet-dir`). The monthly update runs from `jobs/aeronet_update.scrontab` ->
`jobs/aeronet_update.slurm` -> `../aeronet_timebased/examples/chip_slurm/aeronet_update.slurm`.

## Old column layouts
Other programs read the old collocation files by column position, so each surface can set
`average: {layout: <old header file>}`. The `.avg` is then written with exactly the columns
of that header, in its order. The old bookkeeping names are mapped automatically, for example:
- `AERO_LAT` ← `AERO-LAT`
- `MODIS_TIME` ← `mtime`
- `AOD_STD_550_DT` ← `stdaod`
- `num_potential_modis_collocated` ← `potentialnumberaod`
- `Site_name` and the three `num_MODIS_within_*` counts

Any layout column the new output lacks is written as -9999. The full output (all columns) is
also kept as `.avgfull` / `.avgfull.header`. `.avg.layout.txt` lists the filled and the
dropped columns.

| sensor / surface | layout | filled with -9999 |
|---|---|---|
| MODIS C6.1 land | `Collocated_data/headers/modis_land_2018.txt` (129) | none |
| MODIS C6.1 ocean | `Collocated_data/headers/modis_ocean_2018.txt` (151) | none |
| VIIRS DB land | `headers/special_headers/colheader_land_2024_DBVIIRS.txt` (78) | none |
| VIIRS DB ocean | `headers/special_headers/colheader_ocean_2024_DBVIIRS.txt` (80) | none |

VIIRS DT (`viirs_land_2024.txt`, `viirs_ocean_2024.txt`) needs a sensor YAML and a sample granule first.

## Adding a sensor
Copy a YAML in `sensors/`, change paths/names, run `plan` on one granule. Errors name the
problem (missing variable with a "did you mean", wrong dims, wavelength not found).
`vars` may combine lists, e.g. `vars: [*common, *land_only]` (nested lists are flattened).
Per variable: `path`, `name`, optionally `band: <i>` or `wavelength: <nm>` (looked up in the
coordinate variable named after the band dimension). 3-D variables expand to one column per
band, named `<name>_<wavelength>` when a coordinate exists, else `<name>_<i>`; `labels: [..]`
names the bands explicitly (files without wavelength coordinates, e.g. MODIS HDF4), and
`columns: [..]` gives the complete column names (to match old files, e.g.
`Mean_Reflectance_Land1`). `raw: true` keeps stored values without fill masking or scaling
(MODIS `Quality_Assurance_*` bit-flag bytes, averaged as numbers like the old code).

Per surface:
- `ref`: AOD used for the 3x3 standard error and the row check `ref >= valid_min`
- `surface`: optional `{path, value}`; only pixels with that flag value are used (merged land+ocean products such as PACE UAA)
- `count`: last column. `site` = collocated pixels around the same site, `{pixel: <path>}` = that variable at the pixel (e.g. `Number_Valid_Pixels`), `none` = -1

The C code handles netCDF (flat or grouped) and HDF4 (flat, e.g. MODIS C6.1; build with the HDF
module loaded); any numeric type; `_FillValue`, `valid_range`,
`scale_factor` and `add_offset` (CF for netCDF; `scale*(x - offset)` for HDF4); and band
dimensions first or last.
A product that is not a 2-D swath (L3 grid, 1-D lat/lon) needs a new reader branch in `read_var`.

## Output columns
`year`, 49 AERONET columns (`jday` … `AERO-LAT`, `AERO-LON`), `MOD-LAT`, `MOD-LON`, the
`vars` columns, `stdaod`, `mtime`, `potentialnumberaod`. Missing values are `-9999`.
The `.header` is written by the C program itself, so it always matches the rows.

## Differences from the old programs (all intentional)
- **AOD standard error (`stdaod`).** In VIIRS DB the AOD is float32, but the old code read it as short, so `stdaod` was always 0.
- **Potential count (`num_potential` / `potentialnumberaod`).**
  - VIIRS: the old code indexed `Number_Valid_Pixels` with an unsorted index. It was right for only 100 of 226 rows on the sample granule; now it is right for all of them.
  - PACE: a site with a single pixel used to get 0.
- **Neighbour (buddy) check in the 3x3 std.** The old test `(m != j && n != i)` counted only diagonal neighbours. Now all 8 neighbours count, and the std needs at least 2 valid values instead of producing NaN.
- **Fill values.** Fill and out-of-`valid_range` values are written as `-9999`. The old code wrote raw values such as `-999`, which `average_databasev6.pl` already mapped to `-9999`.
- **Dateline.** Longitude differences are wrapped, so collocation now works across the dateline.
- **Robustness of the AERONET reader.**
  - Site IDs with any number of digits are read.
  - The record buffer and the `%1s` / `%3s` scanf targets no longer overflow.

Verified on the VIIRS DB sample granule (`../viirs_collocation_new2024`). The old code, rebuilt with the current netCDF library, and the new code give the same 226 land rows and 1 ocean row. Every column is identical except the items above.

## Notes on the tests
`tests/run_tests.sh` uses data on the UMBC chip cluster: a PACE UAA test granule and the AERONET
database. The synthetic AERONET files in `tests/` work anywhere. `tests/check_average.py` also
runs the old Perl script `../average_process/average_databasev6.pl`, which is not in this
repository; it is only needed for that comparison.
