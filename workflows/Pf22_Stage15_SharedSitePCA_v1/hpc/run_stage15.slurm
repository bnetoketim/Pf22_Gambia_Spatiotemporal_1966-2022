#!/usr/bin/env bash
#SBATCH --job-name=Pf22_Stage15
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=Pf22_Stage15_%j.log
set -euo pipefail
cd /mnt/nas2/BEtoketim/plasmodium/Pf22_Stage15_SharedSitePCA_v1
module load htslib/1.19.1
module load bcftools/1.19
module load plink/2.00
export PYTHONUNBUFFERED=1
python3 hpc/run_stage15.py --threads "${SLURM_CPUS_PER_TASK:-4}" "$@"
