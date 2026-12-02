#!/bin/bash
# End-to-end test on the PACE UAA sample granule, with
#   1. the real AERONET time-based file for 2025-06-04 (rebuilt database, 35 columns + header)
#   2. a SYNTHETIC AERONET file (old header-less format, sites placed inside the granule)
#   3. the same with a co-located second site (9100 at 9000's coordinates) and site 9001
#      split into two separate blocks (as in merged daily files)
# Every output value is re-derived independently with netCDF4 by check_output.py, and the
# per-site averages are compared with average_databasev6.pl and recomputed by check_average.py.
set -e
cd "$(dirname "$0")/.."
# PACE test granule and AERONET database: environment overrides for other servers
G=${PACE_TEST_GRANULE:-/umbc/rs/pi_zzbatmos/users/yshi2/PACE_UAA/uaa_oct2026/Output_test/default/2025/06/04/Pace_L2_Merged_2025155.1350.nc}
AER=${AERONET_TIMEBASED:-/umbc/rs/pi_zzbatmos/common/Data/AERONET/AOD20_timebased}

make -s
for ADIR in $AER tests/aeronet_synthetic tests/aeronet_synthetic_split; do
    OUT=tests/out_$(basename $ADIR)
    echo "== AERONET from $ADIR"
    python3 run_collocation.py run --sensor pace_oci_uaa --start 2025-155 --end 2025-155 \
        --aeronet-dir $ADIR --out $OUT --data-root "$(dirname $G)" --day-glob "$(basename $G)"
    for s in ocean land; do
        python3 tests/check_output.py $OUT/PACE_OCI_UAA_$s.plan $OUT/PACE_OCI_UAA_$s.header $G \
            $ADIR/202506/2025_06_04_level2.0 155.576389 30 $OUT/PACE_OCI_UAA_${s}_2025155_2025155.data
        python3 tests/check_average.py pace_oci_uaa $s $OUT/PACE_OCI_UAA_${s}_2025155_2025155.data \
            $OUT/PACE_OCI_UAA_$s.header $OUT/PACE_OCI_UAA_${s}_2025155_2025155.avg
    done
done
