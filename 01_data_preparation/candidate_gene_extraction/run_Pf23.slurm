#!/usr/bin/env bash
#SBATCH --job-name=Pf23_Gambia_VCF
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --output=Pf23_%j.log

set -euo pipefail

# These paths use the user's stated NAS directory. Change them if your layout differs.
PROJECT_DIR='/mnt/nas2/BEtoketim/plasmodium/Pf23_HPC_Extraction'
PARENT_VCF='/mnt/nas2/BEtoketim/plasmodium/pass_core_PF_GM_ALL_PAMGEN_OTHERS_WGS_updated.vcf'
RESULTS_DIR="$PROJECT_DIR/results"

cd "$PROJECT_DIR"

# To get BGZF + .tbi on the HPC, first load available module(s), if any.
# For example: module load bcftools  OR  module load htslib
# If tools remain absent, this job uses ordinary gzip fallback and reports no .tbi index.

printf 'Host: %s\n' "$(hostname)"
printf 'Parent: %s\n' "$PARENT_VCF"
ls -lh "$PARENT_VCF"

python3 extract_23_targets.py \
    --mode preflight \
    --vcf "$PARENT_VCF" \
    --targets "$PROJECT_DIR/23_target_intervals.tsv" \
    --samples "$PROJECT_DIR/study_samples_1969.txt" \
    --appendix "$PROJECT_DIR/appendix_sites_120_PX1_NFS1.tsv" \
    --outdir "$RESULTS_DIR"

python3 extract_23_targets.py \
    --mode extract \
    --vcf "$PARENT_VCF" \
    --targets "$PROJECT_DIR/23_target_intervals.tsv" \
    --samples "$PROJECT_DIR/study_samples_1969.txt" \
    --appendix "$PROJECT_DIR/appendix_sites_120_PX1_NFS1.tsv" \
    --outdir "$RESULTS_DIR" \
    --allow-gzip-fallback

printf '\nFINISHED. Result files:\n'
ls -lh "$RESULTS_DIR"
