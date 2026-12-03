# Deploying on a new server (first: Triton for PACE OCI)

Everything needed to run the AERONET database and the collocation on another server, and to keep
developing there. Two git repositories hold all the code; data, settings and Claude Code
materials are copied separately (section 2). Sizes are as of December 2026, from UMBC chip.

## 1. Code (git)
```
git clone git@github.com:wingsy1212/Collocation_Sat_AERONET_c.git    # collocation
git clone git@github.com:wingsy1212/AERONET_timebased.git            # AERONET database
```
Pushing from the new server needs GitHub access for user `wingsy1212`: add the server's SSH
public key (`~/.ssh/id_*.pub`) at github.com > Settings > SSH and GPG keys, then check with
`ssh -T git@github.com`. Set the author in each clone:
`git config user.name "Yingxi Shi"; git config user.email yshi2@umbc.edu`.

## 2. Not in git: what to copy from chip
| what | chip location | size | needed? |
|---|---|---|---|
| **AERONET site id list** (ids must stay the same on every server) | `/umbc/rs/pi_zzbatmos/common/Data/AERONET/AERONET_siteid_list/` | 0.2 MB | **required**: copy the whole folder, including `archive/` (it holds the original IDL list that old collocation files use) |
| **AERONET site archive** (level 2.0 all-points per site) | `/umbc/rs/pi_zzbatmos/common/Data/AERONET/AOD20_site_archive/` | 60 GB | **required**, unless you re-download everything (slow, see 4) |
| AERONET daily time-based files | `.../AERONET/AOD20_timebased/` | 20 GB | optional: rebuilt from the archive in about 20 minutes (48 cores). **Copy it together with staging, or copy neither** |
| AERONET staging (per site and year) | `.../AERONET/AOD20_timebased_staging/` | 20 GB | **required if the daily files are copied**: the daily files' `.built_runs` makes the next update incremental, and an incremental build re-assembles each changed day from every site's staging file. (Since Dec 2026 `aeronet_update.py` does a full build when staging is missing.) Without the daily files, staging is rebuilt with them |
| AERONET download history | `.../AERONET/AOD20_updates/` | 21 GB | not needed (raw downloads and logs of chip's runs) |
| AERONET archive audits | `.../AERONET/AOD20_checks/` | 0.6 MB | not needed |
| AERONET all-points snapshot (2026-09-19) | `.../AERONET/AERONET_all_sites_all_points_AOD/` | 58 GB | not needed if the site archive is copied |
| PACE test granule (`tests/run_tests.sh`) | `/umbc/rs/pi_zzbatmos/users/yshi2/PACE_UAA/uaa_oct2026/Output_test/default/2025/06/04/Pace_L2_Merged_2025155.1350.nc` | 2 MB | for the test suite |
| Old column-layout headers (MODIS/VIIRS `.avg` layouts) | `/umbc/rs/pi_zzbatmos/common/Data/Collocated_data/headers/` | small | MODIS/VIIRS only (not PACE); the sensor YAML `layout:` paths point here |
| Old Perl averaging (only for `tests/check_average.py` comparisons) | `/umbc/rs/pi_zzbatmos/users/yshi2/Collocation_C_code/average_process/average_databasev6.pl` | small | optional |
| Old reference collocation files | `/umbc/rs/pi_zzbatmos/common/Data/Collocated_data/` | ~0.5 GB | optional (comparisons) |

Minimal copy for Triton (about 60 GB):
```
rsync -a chip:/umbc/rs/pi_zzbatmos/common/Data/AERONET/AERONET_siteid_list  <AERONET_BASE>/
rsync -a chip:/umbc/rs/pi_zzbatmos/common/Data/AERONET/AOD20_site_archive   <AERONET_BASE>/
rsync -a chip:/umbc/rs/pi_zzbatmos/users/yshi2/PACE_UAA/uaa_oct2026/Output_test/default/2025/06/04/Pace_L2_Merged_2025155.1350.nc <TEST_DIR>/
```
Use the hostname or route that reaches chip from Triton. Copy while no AERONET update is
running on chip; the monthly update runs at 02:00 on the 1st.

## 3. Software on the server
- Python 3.8+ with `numpy`, `pandas`, `pyyaml`, `netCDF4`. Add `scipy` and `matplotlib` for
  `tools/compare_*.py`, and `pyhdf` only for HDF4 sensors such as MODIS.
- A C compiler and the netCDF-C library (`nc-config` on the PATH). HDF4 (`$EBROOTHDF` or
  equivalent) is needed only for MODIS. Build with `make clean; make` in the collocation clone.
  The Makefile embeds library paths, so the binary also runs later without modules.
- `perl` (optional, for the Perl comparison test).
- Internet access to `aeronet.gsfc.nasa.gov`, for AERONET updates.

## 4. AERONET database on the new server
With the site list and the site archive copied to `<AERONET_BASE>`:
```
cd AERONET_timebased
python aeronet_update.py --base <AERONET_BASE> --workers <N>
```
The first run downloads what AERONET processed since chip's last update, audits the archive, and
builds all daily files from 2000 (a full build, because no daily files exist there yet). Later
runs are incremental. Without a copied archive:
`--site-list-seed <copied list>/aeronet_site_name_id_current.txt`. With `--init-from <snapshot>`
it starts from an AERONET bulk snapshot; with neither, it downloads every site's whole record
(many hours). Check the installation with `bash tests/test_small.sh <python>`, which takes
about a minute.

## 5. Collocation on the new server
1. **Environment for research runs:**
   ```
   export AERONET_TIMEBASED=<AERONET_BASE>/AOD20_timebased
   export AERONET_SITE_LIST=<AERONET_BASE>/AERONET_siteid_list/aeronet_site_name_id_current.txt
   ```
   Systematic runs take both paths from the server config instead.
2. **Tests:**
   `PACE_TEST_GRANULE=<TEST_DIR>/Pace_L2_Merged_2025155.1350.nc bash tests/run_tests.sh`
   (the AERONET database must contain 2025-06-04). Expect "0 problems".
3. **Sensor YAML for the server's PACE data:** `sensors/pace_oci_uaa.yaml` describes the UAA
   test-run output (`Pace_L2_Merged_YYYYJJJ.HHMM.nc`). If Triton holds other PACE files, such as
   operational `PACE_OCI.*.L2.AER_UAA.*.nc` or a newer UAA version, check the YAML against one
   file with
   `python run_collocation.py plan --sensor pace_oci_uaa --sample <granule>`. It reports any
   missing or renamed variable. If needed, copy the YAML to a new name and change `files:`
   (`day_glob`, `time_regex`) and the variable paths.
4. **Server config:** fill in `servers/triton.yaml`, replacing the `/PATH/TO` entries: the
   AERONET paths from step 4, `output_root`, and the product's `data_root`, `start` and, if the
   directory layout differs, `day_glob`. Then:
   ```
   python systematic_update.py --server servers/triton.yaml --dry-run    # shows the work
   python systematic_update.py --server servers/triton.yaml              # first full run
   ```
5. **Schedule:** run the AERONET update, then the systematic update, monthly.
   - SLURM servers: a `scrontab` job, adapted from `AERONET_timebased/examples/chip_slurm/` and
     `jobs/systematic_update.slurm` (account, partition, paths, python).
   - cron-only servers: `servers/cron.example`.

## 6. Claude Code (to continue development there)
| what | chip location | copy to (on the new server) |
|---|---|---|
| Skill `aeronet-collocation` (how this system works, decisions, pitfalls) | `~/.claude/skills/aeronet-collocation/` | `~/.claude/skills/aeronet-collocation/` |
| Skill `pace-uaa-chip` (PACE UAA algorithm work) | `~/.claude/skills/pace-uaa-chip` is a link to the group copy `/umbc/rs/pi_zzbatmos/users/zzbatmos/claude/.claude/skills/pace-uaa-chip/`: copy that folder | `~/.claude/skills/pace-uaa-chip/` |
| Project memory: collocation (goal, standards, server inventory, AERONET review) | `~/.claude/projects/-umbc-rs-pi-zzbatmos-users-yshi2-Collocation-C-code/memory/` | `~/.claude/projects/<encoded working dir>/memory/` |
| Project memory: PACE UAA | `~/.claude/projects/-umbc-rs-pi-zzbatmos-users-yshi2-PACE-UAA/memory/` | the same, for the PACE working dir |
| This conversation (optional, to resume it) | `~/.claude/projects/-umbc-rs-pi-zzbatmos-users-yshi2-Collocation-C-code/2e097cf3-fdc7-4e59-9df6-8489258d2c52.jsonl` (11 MB) | `~/.claude/projects/<encoded working dir>/`, then `claude --resume 2e097cf3-fdc7-4e59-9df6-8489258d2c52` from that working dir |
| rclone (Google Drive) configuration, if used there | `~/.config/rclone/rclone.conf` | it contains an access token: copy it privately, never into git |

`<encoded working dir>` is the absolute path of the directory you start `claude` in, with every
`/` replaced by `-`. For example, `/home/yshi2/work/Collocation` becomes
`-home-yshi2-work-Collocation`. The skill and memory still describe chip paths; update them as the
Triton paths become known. The `chip-cpu` skill is specific to chip and is not needed there.

## 7. What keeps running on chip
- The monthly AERONET update (`scrontab`, 02:00 on the 1st; job `aeronet_update`) keeps chip's
  database current. Remove it with
  `SLURM_CONF=/cm/shared/apps/slurm/var/etc/chip-cpu/slurm.conf scrontab -r` if chip should stop.
- No systematic collocation product is scheduled on chip; `servers/chip.yaml` is for testing.
