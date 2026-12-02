# Project goal: automatic satellite / AERONET collocation on every server

One code base (this repo + [AERONET_timebased](https://github.com/wingsy1212/AERONET_timebased)),
deployed on each processing server, keeps an AERONET level 2.0 time-based database and the
satellite collocations up to date automatically. The same code also runs one-off research
collocations.

| server | satellites | status |
|---|---|---|
| windhoek | MODIS Terra/Aqua (MxD04, C6.1 and later); ABI (geostationary, new collocation strategy, later) | MODIS tested on chip |
| Wisconsin SIPS | VIIRS SNPP, NOAA-20, NOAA-21, NOAA-22, ... | VIIRS DB SNPP tested on chip |
| Triton | PACE OCI (UAA) | tested on chip |
| chip (UMBC) | development and testing | AERONET database live, monthly update running |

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
| Systematic collocation update (new granules + AERONET-changed days, merge into products, state) | **to do** |
| Server configuration (data roots, sensors, output root, scheduler) separate from the sensor YAMLs | **to do** |
| Research AERONET input: level 1.5 / campaign / custom site files into a separate database | **to do** (tools exist; needs input options) |
| Sensor configs: VIIRS SNPP/NOAA-20/21/22 (DB and DT), MODIS Terra, PACE on Triton | partly (VIIRS DB SNPP, MODIS Aqua, PACE) |
| Portable build of `collocate` on each server (netCDF, HDF4) | to check per server |
| Geostationary (ABI) collocation strategy | later |
