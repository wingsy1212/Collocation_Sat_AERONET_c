#!/bin/bash
# Systematic collocation update on triton. Run it after the monthly AERONET update
# (chained after it or as a later scrontab line).  No --account / --qos on triton.
#SBATCH --job-name=systematic_update
#SBATCH --partition=research
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=/mnt/mfs/yshi1/collocation/logs/%x-%j.out

CODE=/accounts/yshi1/git/Collocation_system
cd $CODE && source servers/triton.env
python3 systematic_update.py --server servers/triton.yaml --workers 16
