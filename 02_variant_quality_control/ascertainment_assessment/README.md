# Pf22 Stage 11: 22-gene ascertainment and provenance audit

This workflow **does not** perform new resistance association or evolutionary tests. It is the follow-on to the incomplete Stage 10 inventory, whose uploaded ZIP contained only header/FORMAT/contig files and no metadata report.

## Run from your established manuscript root on Mac

```bash
cd "$HOME/Documents/non_conventional_manuscript/plasmodium/"
unzip -q "$HOME/Downloads/Pf22_Stage11_Ascertainment_Provenance_v1.zip"
python3 Pf22_Stage11_Ascertainment_Provenance_v1/run_stage11.py --root "$PWD"
zip -qr Pf22_Stage11_results.zip Pf22_Stage11_Ascertainment_Provenance_v1/results
```

All input paths are configurable (`python3 ... --help`). Required inputs already generated in earlier project stages:

* `Pf22_results_v2/Pf22_TARGETS_1969.vcf.gz`
* `Pf22_Stage1_QC_Metadata_v1/results/metadata_linked_1969.tsv`
* `Pf22_Stage5_22Gene_v2/results/sample_gene_GT_callability_all22.tsv.gz`
* `Pf22_Stage6_PanelReadiness_v1/results/Pf22_site_readiness_all22.tsv`

Only Python standard-library modules are required. If prior results are only ZIP archives, unzip the respective results before running.

## What is generated

1. All-22-gene, three-depth-scenario site-level pre-/post-2016 callability asymmetry.
2. Per-isolate whole-panel variant-site callability (GT recorded, DP >=5, DP >=10).
3. Year-by-region distributions of sample-specific callability (with sample counts).
4. All-22-gene annual sample-specific callability distributions.
5. Direct VCF GT/DP missingness by era and gene. Missing GT is **never** treated as reference genotype or zero coverage.
6. Original VCF header source commands indexed for further investigation.
7. Explicit **unresolved** sample-to-sequencing-release mapping table (not invented provenance).
8. Validation report comparing directly rescanned VCF GT with Stage 5 sample-gene GT counts.

## Provenance materials still required for definitive adjudication

Obtain the original source study/sample manifest, original per-release VCF or gVCF references, joint-genotyping/merging documentation, sequencing platform and batch metadata, and callable-mask or genome-wide depth/coverage QC where available. Until these are linked by sample ID, a source-processing explanation of missingness remains a *hypothesis*.

Do **not** freeze marker-level temporal inclusion, infer haploid allele frequencies from diploid-coded calls, or label variants as resistance markers on the basis of this inventory.
