#!/usr/bin/env bash
#SBATCH --job-name=Pf22_Stage14_GW
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=48:00:00
#SBATCH --output=Pf22_Stage14_%j.log

set -euo pipefail
PROJECT='/mnt/nas2/BEtoketim/plasmodium'
PACKAGE="$PROJECT/Pf22_Stage14_GenomewideRecovery_v1"
SOURCE="$PROJECT/pass_core_PF_GM_ALL_PAMGEN_OTHERS_WGS_updated.vcf"
cd "$PACKAGE"
# Load your site's htslib module if 'bgzip'/'tabix' are not already in PATH.
module load htslib/1.19.1
command -v python3 >/dev/null || { echo 'ERROR: Python3 missing'; exit 1; }
command -v bgzip >/dev/null || { echo 'ERROR: bgzip missing; load appropriate htslib module'; exit 1; }
command -v tabix >/dev/null || { echo 'ERROR: tabix missing; load appropriate htslib module'; exit 1; }
python3 hpc/01_preflight_parent.py \
  --source "$SOURCE" --roster inputs/study_samples_1969.txt --outdir results_hpc --minimum-source-bytes 100000000000
python3 hpc/02_extract_study_genomewide.py \
  --source "$SOURCE" \
  --roster inputs/study_samples_1969.txt \
  --sentinels inputs/Pf22_22gene_GT_sentinels.tsv \
  --outdir results_hpc \
  --min-retained-sites 50000
printf '\nCOMPLETE: reports and genotype VCF in %s/results_hpc\n' "$PACKAGE"
