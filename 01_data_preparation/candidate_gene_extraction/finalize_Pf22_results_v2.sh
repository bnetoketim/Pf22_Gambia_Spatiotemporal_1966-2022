#!/usr/bin/env bash
# Finalise the existing indexed, study-subset nuclear-target VCF.
# DOES NOT reread the 125 GB parent VCF and DOES NOT change genotypes.
set -euo pipefail

ROOT="${1:-/mnt/nas2/BEtoketim/plasmodium/Pf23_HPC_Extraction}"
INPUT="$ROOT/results"
OUT="$ROOT/Pf22_results_v2"
VCF_IN="$INPUT/Pf23_TARGETS_1969.bgzf.vcf.gz"
VCF_OUT="$OUT/Pf22_TARGETS_1969.vcf.gz"
ROSTER="$ROOT/study_samples_1969.txt"

for tool in bcftools tabix gzip sha256sum sort diff cmp awk wc; do
  command -v "$tool" >/dev/null 2>&1 || { echo "ERROR: $tool not available. On HPC, first run: module load bcftools/1.19 htslib/1.19.1" >&2; exit 1; }
done
for required in "$VCF_IN" "$ROSTER" "$ROOT/23_target_intervals.tsv" "$INPUT/Pf23_gene_coverage.tsv" "$INPUT/Pf23_variant_catalog_study_QC.tsv" "$INPUT/Pf23_appendix_allele_presence.tsv" "$INPUT/Pf23_source_contig_audit.tsv" "$INPUT/Pf23_EXTRACTION_REPORT.txt"; do
  [[ -s "$required" ]] || { echo "ERROR: Missing or empty required file: $required" >&2; exit 1; }
done

mkdir -p "$OUT/source_provenance"

# Copy, do not rename or delete the original.
cp -f "$VCF_IN" "$VCF_OUT"
gzip -t "$VCF_OUT"
# Rebuild a matching TBI index for the newly named BGZF VCF.
tabix -f -p vcf "$VCF_OUT"

# Construct the 22-gene-only manifest and coverage table.
awk -F '\t' 'NR==1 || $1 != "PF3D7_MIT02300"' \
  "$ROOT/23_target_intervals.tsv" > "$OUT/Pf22_target_intervals.tsv"
awk -F '\t' 'NR==1 || $1 != "PF3D7_MIT02300"' \
  "$INPUT/Pf23_gene_coverage.tsv" > "$OUT/Pf22_gene_coverage.tsv"
cp -f "$INPUT/Pf23_variant_catalog_study_QC.tsv" "$OUT/Pf22_variant_catalog_study_QC.tsv"
cp -f "$INPUT/Pf23_appendix_allele_presence.tsv" "$OUT/Pf22_appendix_allele_presence.tsv"
cp -f "$INPUT/Pf23_source_contig_audit.tsv" "$OUT/Pf22_source_contig_audit.tsv"
cp -f "$ROSTER" "$OUT/Pf22_study_samples_1969.txt"
cp -f "$INPUT/Pf23_EXTRACTION_REPORT.txt" "$OUT/source_provenance/Pf23_ORIGINAL_EXTRACTION_REPORT.txt"
cp -f "$ROOT/23_target_intervals.tsv" "$OUT/source_provenance/23_target_intervals_ORIGINAL.tsv"

bcftools query -l "$VCF_OUT" > "$OUT/Pf22_VCF_sample_ids.txt"
vcf_samples=$(wc -l < "$OUT/Pf22_VCF_sample_ids.txt" | tr -d ' ')
roster_samples=$(wc -l < "$ROSTER" | tr -d ' ')
[[ "$vcf_samples" -eq 1969 && "$roster_samples" -eq 1969 ]] || {
  echo "ERROR: Expected 1,969 samples in both VCF and roster; observed $vcf_samples and $roster_samples." >&2
  exit 1
}
if ! diff -u <(LC_ALL=C sort "$ROSTER") <(LC_ALL=C sort "$OUT/Pf22_VCF_sample_ids.txt") > "$OUT/Pf22_sample_roster_diff.txt"; then
  echo "ERROR: VCF sample IDs do not match the study roster. See Pf22_sample_roster_diff.txt." >&2
  exit 1
fi
# Remove the empty diff if it matches, so readers cannot mistake it for a failure.
rm -f "$OUT/Pf22_sample_roster_diff.txt"

if cmp -s "$ROSTER" "$OUT/Pf22_VCF_sample_ids.txt"; then
  sample_order_match="YES"
else
  sample_order_match="NO (IDs identical, order differs)"
fi

variant_count=$(bcftools index -n "$VCF_OUT")
px1_count=$(bcftools view -H -r 'Pf3D7_07_v3:889883-899213' "$VCF_OUT" | wc -l | tr -d ' ')
nfs1_count=$(bcftools view -H -r 'Pf3D7_07_v3:1156175-1158838' "$VCF_OUT" | wc -l | tr -d ' ')
manifest_count=$(awk 'NR>1 {n++} END {print n+0}' "$OUT/Pf22_target_intervals.tsv")
coverage_count=$(awk 'NR>1 {n++} END {print n+0}' "$OUT/Pf22_gene_coverage.tsv")

[[ "$variant_count" -eq 8011 && "$px1_count" -eq 644 && "$nfs1_count" -eq 246 && "$manifest_count" -eq 22 && "$coverage_count" -eq 22 ]] || {
  echo "ERROR: QC counts differ from verified extraction. VCF $variant_count; PX1 $px1_count; NFS1 $nfs1_count; manifest $manifest_count; coverage $coverage_count." >&2
  exit 1
}

sha=$(sha256sum "$VCF_OUT" | awk '{print $1}')
cat > "$OUT/Pf22_FINALIZATION_REPORT.txt" <<EOF
PF22 NUCLEAR-TARGET STUDY CALLSET: FINALIZATION REPORT
Generated UTC: $(date -u '+%Y-%m-%dT%H:%M:%SZ')
Authoritative candidate VCF: Pf22_TARGETS_1969.vcf.gz
Original extraction retained: $INPUT
Original extraction report: source_provenance/Pf23_ORIGINAL_EXTRACTION_REPORT.txt
Source parent: pass_core_PF_GM_ALL_PAMGEN_OTHERS_WGS_updated.vcf (original 4,469 samples; NOT rescanned)
Targets selected: 22 nuclear genes (CYTB intentionally excluded because no mitochondrial VCF records)
VCF samples retained: $vcf_samples
Roster sample IDs: $roster_samples
Exact sample ID set match: YES
Exact sample ID order match: $sample_order_match
Variant records: $variant_count (unfiltered target-overlap records after upstream PASS restriction)
PX1 interval records: $px1_count
NFS1 interval records: $nfs1_count
VCF type: BGZF (valid gzip) with fresh .tbi index
VCF sha256: $sha
Study-specific site QC: NOT YET FINALISED
Study-specific time / region metadata join: NOT YET VERIFIED HERE
PX1 E1023G chr7:895277 A>G: ABSENT from this parent VCF, not assumed reference; exclude from this source-based modelling pending independent source comparison
Original genotype GT, AD/DP/GQ when present: unchanged
Cohort AC/AN/AF: Do not use parent cohort estimates; recalculate from these 1,969 sample columns using a documented treatment for 0/1 calls
Target-gene specificity: intervals include noncoding/intergenic overlaps; apply gene-ID consequence filters at analysis stage as appropriate
CYTB: omitted deliberately from the 22-gene study scope; do not claim zero mitochondrial variants
EOF

echo "SUCCESS: $OUT"
echo "VCF: $VCF_OUT"
echo "Samples: $vcf_samples, variants: $variant_count, PX1: $px1_count, NFS1: $nfs1_count, genes: $manifest_count"
echo "Report: $OUT/Pf22_FINALIZATION_REPORT.txt"
