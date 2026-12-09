#!/bin/bash
#SBATCH --job-name=Pf22_Stage18
#SBATCH --partition=main
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=Pf22_Stage18_%j.log
set -euo pipefail
cd /mnt/nas2/BEtoketim/plasmodium/Pf22_Stage18_TreatmentEra_v1
module load htslib/1.19.1
module load bcftools/1.19
source_vcf=/mnt/nas2/BEtoketim/plasmodium/Pf22_Stage14_GenomewideRecovery_v1/results_hpc/Pf22_Stage14_study1969_nuclear_PASS_biallelic_SNP_GT_DP_GQ.vcf.gz
out="results_markers_${SLURM_JOB_ID}"
mkdir "$out"
[[ -s "$source_vcf" && -s "$source_vcf.tbi" ]]
bcftools --version > "$out/software_versions.txt"
python3 --version >> "$out/software_versions.txt"
bcftools view -R inputs/marker_regions.tsv -Oz -o "$out/markers.vcf.gz" "$source_vcf"
bcftools index -t "$out/markers.vcf.gz"
python3 hpc/audit_markers.py "$out/markers.vcf.gz" "$out" inputs
# archive complete output only after successful validation
archive="Pf22_Stage18_marker_reports_${SLURM_JOB_ID}.tar.gz"
tar -czf "$archive" "$out"
ln -sfn "$archive" Pf22_Stage18_marker_reports_latest.tar.gz
ls -lh "$archive"
