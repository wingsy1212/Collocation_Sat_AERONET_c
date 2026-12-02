#!/bin/bash
# Monthly AERONET update, run by the scrontab entry (jobs/aeronet_update.scrontab).
# The code lives in ../aeronet_timebased (git repo); this wrapper only keeps the scheduled path.
#SBATCH --job-name=aeronet_update
#SBATCH --cluster=chip-cpu
#SBATCH --account=pi_zzbatmos
#SBATCH --partition=2021
#SBATCH --qos=medium
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=20:00:00
#SBATCH --output=/umbc/rs/pi_zzbatmos/users/yshi2/Collocation_C_code/collocation/jobs/slurm-%x-%j.out

exec /bin/bash /umbc/rs/pi_zzbatmos/users/yshi2/Collocation_C_code/aeronet_timebased/examples/chip_slurm/aeronet_update.slurm
