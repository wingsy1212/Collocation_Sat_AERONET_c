# Project goal: automatic satellite / AERONET collocation on every server

One code base (this repo + [AERONET_timebased](https://github.com/wingsy1212/AERONET_timebased)),
deployed on each processing server, keeps an AERONET level 2.0 time-based database and the
satellite collocations up to date automatically. The same code also runs one-off research
collocations.

| server | satellites | scheduler | status |
|---|---|---|---|
| windhoek | MODIS Terra and Aqua; ABI on GOES-16/17/18/19 (18 and 19 replace 16 and 17: really GOES-East and GOES-West); Himawari 18/19 (19 replaces 18) | **cron only (no SLURM)** | MODIS Aqua tested on chip; GEO strategy to develop |
| Wisconsin SIPS | VIIRS DT and DB: SNPP, NOAA-20, NOAA-21 (NOAA-22 later) | SLURM + cron | VIIRS DB SNPP tested on chip |
| Triton | PACE OCI (UAA) | SLURM + cron | tested on chip |
| chip (UMBC) | development and testing | SLURM | AERONET database live, monthly update running |

## Standards for the permanent (systematic) products
**Periods:** `.avg` site/granule averages are written **one file per year** per sensor per
surface. Pixel-level files are written **one file per month**, with a header line.

**Collocation criteria** are inputs: the time window goes to the C code and the distance filter
to the averaging step. They are kept as named, editable presets:

| preset | distance filter | time window | used for |
|---|---|---|---|
| `leo` | 27.5 km | ±30 min | default for every low-earth-orbit sensor (MODIS, PACE, VIIRS, others) |
| `geo` | 20 km | ±15 min | any comparison with a geostationary sensor (ABI, Himawari, FCI), including GEO vs LEO |

- A GEO product has only the `geo` setting.
- A LEO product used in a GEO comparison needs a **separate run** with `geo`, written as its own
  product. A LEO run always states which preset it uses.
- The presets must stay editable. Finer-resolution products will later need their own spatial
  and temporal criteria, so a product names its preset, and research runs can override any value.

## Two modes

### Systematic (operational, automatic)
Runs on a schedule (monthly, after AERONET's update) on every server:
1. **AERONET database:** `aeronet_update.py` updates the site list, downloads new and reprocessed
   level 2.0 data, audits the archive and rebuilds the changed days. It is done and in
   production on chip.
2. **Collocation update, per sensor configured on the server:**
   - collocate **new satellite granules** (any granule without a per-granule result);
   - **recollocate the granules of every day whose AERONET data changed**, using the
     `changes.csv` of the AERONET runs not yet applied. Granules within the time window of
     midnight are included for the neighbouring day;
   - **merge into the permanent products**, which are rebuilt only for the months or years
     touched: monthly pixel-level files (with header) and site/granule averages (`.avg`, in the
     old column layouts);
   - record which AERONET runs and granules have been applied, so a failed run is completed
     next time and nothing is done twice.
3. Report what changed, with the failures listed for retry.

### Research (on demand)
For a chosen period, into its own output folder; the systematic products are never touched:
- **AERONET input of choice:**
  - the systematic database;
  - a separate database built from other input, such as a field campaign (DRAGON), level 1.5,
    a site subset or files supplied by the campaign;
  - in each case run through the same tools (archive, audit, SDA, time-based files).
- **Satellite input of choice:** the operational archive, or a test version (another data
  root or collection, through a sensor YAML).
- **Output:** the current format (per-granule files, combined `.data` and `.avg` for the run's
  period, monthly pixel files).

## Building blocks and what is still to do
| piece | status |
|---|---|
| AERONET download / audit / time-based build (`AERONET_timebased`) | done, portable, monthly on chip |
| Collocation, polar orbiters (netCDF/HDF4, by-name YAML, per-granule, resume) | done |
| Averaging in old layouts, validation and comparison tools | done |
| Monthly pixel-level files with header | done |
| Systematic collocation update (new granules + AERONET-changed days, monthly pixel + yearly avg, state) | done (`systematic_update.py`, tested on chip Dec 2026) |
| Criteria presets (`leo`, `geo`) in `config/criteria.yaml`; `--criteria` for research runs | done |
| Server configuration (data roots, sensors, output root) separate from the sensor YAMLs | done (`servers/`; chip set up, windhoek/sips/triton templates with TODO paths) |
| Deploy on windhoek, SIPS, Triton (paths, build of `collocate`, schedule) | **to do** |
| Research AERONET input: level 1.5 / campaign / custom site files into a separate database | **to do** (tools exist; needs input options) |
| Sensor configs: VIIRS SNPP/NOAA-20/21/22 (DB and DT), MODIS Terra, PACE on Triton | partly (VIIRS DB SNPP, MODIS Aqua, PACE) |
| Portable build of `collocate` on each server (netCDF, HDF4) | to check per server |
| Geostationary (ABI) collocation strategy | later |
