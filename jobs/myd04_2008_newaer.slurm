#!/bin/bash
# MODIS Aqua C6.1, 2008, land and ocean: collocation with the rebuilt AERONET database
# (AOD20_timebased), compared with
#   - the reference collocation files (MODISC61_mostupdated/MYD/MYD_{land,ocean}.avg)
#   - the same new code run with the old 2008 AERONET files (Timebased_AERONET, IDL era)
# so the effect of the AERONET database is separated from the effect of the code.
#SBATCH --job-name=myd04_2008_newaer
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
export PATH=/umbc/rs/zzbatmos/users/yshi2/conda_envs/ame/bin:$PATH
cd /umbc/rs/pi_zzbatmos/users/yshi2/Collocation_C_code/collocation
AER=/umbc/rs/pi_zzbatmos/common/Data/AERONET
REF=/umbc/rs/pi_zzbatmos/common/Data/Collocated_data
RUNS=/umbc/rs/pi_zzbatmos/users/yshi2/Collocation_C_code/collocation_runs
NEW=$RUNS/MYD04_C61_2008_AOD20            # new AERONET database
OLD=$RUNS/MYD04_C61_2008_oldAER           # old 2008 AERONET files (ocean; land exists already)
OLDLAND=$RUNS/MYD04_C61_2008_land

# collocation (default AERONET dir = new database); ocean also with the old files
python3 run_collocation.py run --sensor modis_c61_myd04 --surface land ocean \
    --start 2008-001 --end 2008-366 --out $NEW --workers 48
python3 run_collocation.py run --sensor modis_c61_myd04 --surface ocean \
    --start 2008-001 --end 2008-366 --out $OLD --workers 48 --aeronet-dir $AER/Timebased_AERONET

# averages without the distance filter (as the reference files)
for D in $NEW $OLD; do
    for S in land ocean; do
        [ -f $D/MYD04_C61_${S}_2008001_2008366.data ] || continue
        python3 run_collocation.py average --sensor modis_c61_myd04 --surface $S \
            --data $D/MYD04_C61_${S}_2008001_2008366.data --max-km 0 \
            --out $D/MYD04_C61_${S}_2008001_2008366_nodist.avg
    done
done

cmp() {  # cmp <new avg> <ref avg> <ref header> <surface> <out dir>
    if [ "$4" = land ]; then SAT=Corrected_Optical_Depth_Land2; EE="--ee-abs 0.05 --ee-rel 0.15"
    else SAT=Effective_Optical_Depth_Average_Ocean2; EE="--ee-abs 0.04 --ee-rel 0.10 --ee-abs-low 0.02 --ee-rel-low 0.10"; fi
    python3 tools/compare_reference.py --new $1 --new-header $1.header --new-time MODIS_TIME \
        --ref $2 --ref-header $3 --year 2008 --sat $SAT --ref-sat $SAT --aeronet AOD_554nm $EE --out $5
    python3 tools/compare_columns.py $1 $2 $3 --year 2008 --out $5/columns.csv > $5/columns.txt
}
H=$REF/headers
for V in "" _nodist; do
    # new database vs reference files
    cmp $NEW/MYD04_C61_land_2008001_2008366$V.avg  $REF/MODISC61_mostupdated/MYD/MYD_land.avg  $H/modis_land_2018.txt  land  $NEW/compare_land_vs_reference$V
    cmp $NEW/MYD04_C61_ocean_2008001_2008366$V.avg $REF/MODISC61_mostupdated/MYD/MYD_ocean.avg $H/modis_ocean_2018.txt ocean $NEW/compare_ocean_vs_reference$V
    # new database vs old AERONET files (same code)
    cmp $NEW/MYD04_C61_land_2008001_2008366$V.avg  $OLDLAND/MYD04_C61_land_2008001_2008366$V.avg $H/modis_land_2018.txt  land  $NEW/compare_land_vs_oldAER$V
    cmp $NEW/MYD04_C61_ocean_2008001_2008366$V.avg $OLD/MYD04_C61_ocean_2008001_2008366$V.avg     $H/modis_ocean_2018.txt ocean $NEW/compare_ocean_vs_oldAER$V
done
grep -h "" $NEW/compare_*/summary.txt | head -0
echo done
