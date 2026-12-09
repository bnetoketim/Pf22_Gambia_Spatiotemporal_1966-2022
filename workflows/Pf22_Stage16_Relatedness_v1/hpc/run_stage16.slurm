#!/usr/bin/env bash
#SBATCH --job-name=Pf22_Stage16
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=Pf22_Stage16_%j.log
set -euo pipefail
cd /mnt/nas2/BEtoketim/plasmodium/Pf22_Stage16_Relatedness_v1
module load plink/2.00
export PYTHONUNBUFFERED=1
python3 hpc/export_stage16.py --threads "${SLURM_CPUS_PER_TASK:-4}"
