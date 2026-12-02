#!/bin/bash
# Systematic collocation update on a SLURM server (example: UMBC chip). Run it after the monthly
# AERONET update, e.g. as a second scrontab line 1-2 days later, or chained after it.
#SBATCH --job-name=systematic_update
#SBATCH --account=pi_zzbatmos
#SBATCH --partition=2021
#SBATCH --qos=medium
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=160G
#SBATCH --time=24:00:00

CODE=/umbc/rs/pi_zzbatmos/users/yshi2/Collocation_C_code/collocation
SERVER=servers/chip.yaml
export PATH=/umbc/rs/zzbatmos/users/yshi2/conda_envs/ame/bin:$PATH     # python with numpy, pandas, yaml, netCDF4, pyhdf
cd $CODE && python3 systematic_update.py --server $SERVER --workers 48
