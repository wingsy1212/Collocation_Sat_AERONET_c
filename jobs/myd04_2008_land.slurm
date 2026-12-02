#!/bin/bash
# MODIS Aqua C6.1 land, 2008: collocate (+-30 min), average (QA 3, 27.5 km) in the old
# modis_land_2018 column layout, and compare with the reference collocation
# (MODISC61_mostupdated/MYD/MYD_land.avg).  Also averages without a distance filter
# (old help_perl.pro passed the misspelled --lanlon_km_diff, so the old files likely had none).
#SBATCH --job-name=myd04_2008_land
#SBATCH --cluster=chip-cpu
#SBATCH --account=pi_zzbatmos
#SBATCH --partition=2021
#SBATCH --qos=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=160G
#SBATCH --time=04:00:00
#SBATCH --output=jobs/slurm-%x-%j.out

set -e
cd /umbc/rs/pi_zzbatmos/users/yshi2/Collocation_C_code/collocation
OUT=/umbc/rs/pi_zzbatmos/users/yshi2/Collocation_C_code/collocation_runs/MYD04_C61_2008_land
REF=/umbc/rs/pi_zzbatmos/common/Data/Collocated_data
TAG=MYD04_C61_land_2008001_2008366

python3 run_collocation.py run --sensor modis_c61_myd04 --surface land \
    --start 2008-001 --end 2008-366 --out $OUT --workers 48
python3 run_collocation.py average --sensor modis_c61_myd04 --surface land \
    --data $OUT/$TAG.data --max-km 0 --out $OUT/${TAG}_nodist.avg

for V in "" _nodist; do
    python3 tools/compare_reference.py \
        --new $OUT/$TAG$V.avg --new-header $OUT/$TAG$V.avg.header --new-time MODIS_TIME \
        --ref $REF/MODISC61_mostupdated/MYD/MYD_land.avg --ref-header $REF/headers/modis_land_2018.txt \
        --year 2008 --sat Corrected_Optical_Depth_Land2 --ref-sat Corrected_Optical_Depth_Land2 \
        --aeronet AOD_554nm --out $OUT/compare$V
done
python3 tests/check_average.py modis_c61_myd04 land $OUT/$TAG.data $OUT/MYD04_C61_land.header $OUT/$TAG.avg
