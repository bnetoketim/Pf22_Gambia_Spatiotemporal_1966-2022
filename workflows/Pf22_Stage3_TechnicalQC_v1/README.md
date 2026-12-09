# Pf22 Stage 3: Technical QC and ascertainment decision support

This is a **diagnostic analysis**, not a final filtering or allele-frequency analysis. It reads the finalised 8,011-site BGZF VCF and validated Stage 1 metadata, and cross-checks the Stage 2 6,320-site / 535-candidate summaries. The original VCF is never modified. No variants or samples are dropped. The 2016 boundary is descriptive only.

## Installation

From a Mac Terminal (Rscript and Python 3 required):

```bash
cd "$HOME/Documents/non_conventional_manuscript/plasmodium/"
unzip -q "$HOME/Downloads/Pf22_Stage3_TechnicalQC_v1.zip"
Rscript Pf22_Stage3_TechnicalQC_v1/run_Pf22_Stage3.R
```

**Expected inputs at the permanent working-directory root:**

- `Pf22_results_v2/Pf22_TARGETS_1969.vcf.gz`
- `Pf22_Stage1_QC_Metadata_v1/results/metadata_linked_1969.tsv`
- `Pf22_Stage2_Audit_v1/results/gene_site_era_sensitivity.tsv`
- `Pf22_Stage2_Audit_v1/results/polymorphic_candidate_technical_QC.tsv`
- `Pf22_Stage2_Audit_v1/results/year_weighted_GT_completeness.tsv`

The script stops if an input is absent or if genotype/technical counts disagree with Stage 2.

## Outputs

Under `Pf22_Stage3_TechnicalQC_v1/results/`:

- `STAGE3_DIAGNOSTIC_REPORT.txt`: verification and interpretive caveats.
- `candidate_site_era_genotype_quality.tsv`: for **535** gene-annotated candidate sites (>=5 ALT carriers), separate records for pre-2016 and 2016 onward. Counts of pure-ref, pure-ALT, mixed, missing, DP>=5/10/20, and GQ/RGQ availability/quality.
- `candidate_site_year_region_genotype_quality.tsv`: the same QC counts across 33 observed year-by-region strata (these are *not* final allele frequencies).
- `candidate_era_technical_aggregate.tsv`: cohort-stratified candidate-site callability and technical-quality counts, with repeated sample-by-site observations distinguished from sample totals.
- `all_gene_sites_ascertainment_classes.tsv`: **all 6,320** gene-ID-supported sites, with diagnostic cross-period labels and threshold sensitivity.
- `gene_ascertainment_decision_support.tsv`: gene-level diagnostic summary for all 22 targets.
- `figure_GT_completeness_mature.png/.pdf` and `figure_gene_comparability_mature.png/.pdf`: muted navy/teal/clay figures generated in base R.

The output directory is recreated as needed, but source VCF, Stage 1 and Stage 2 inputs are read-only. Re-running replaces Stage 3 output files.

## Scientific caveats

- A missing GT is not evidence of 0/0. The absent PX1 E1023G allele is not imputed.
- The 2016 era split is a **diagnostic convenience**, not a defined historical transition or proof of a pipeline change.
- ALT carriers include GT=0/1; separate `n_alt_only` and `n_mixed` are provided to support explicit treatment of mixed calls.
- `RGQ` is reference confidence and must not be treated as synonymous with `GQ`. `DP>=10`, `GQ>=20`, and `RGQ>=20` here are **sensitivity checks only**; the joint rules will require biological and technical justification before modelling.
- The source VCF is an upstream PASS subset; inability to observe a genotype at a site may reflect missing calls, variant calling, source filtering, batch effects, or assay biology. This code does **not** identify the cause.
- The `candidate_site_year_region_genotype_quality.tsv` counts are descriptive; tiny group sizes (e.g., early years and sparse regional strata) preclude some independent year-by-region comparisons.
- The 535 candidate sites do not represent all 6,320 gene-supported sites. Therefore aggregate Stage 3 candidate-site call rates are **conditional on candidate selection** and cannot substitute for Stage 2 whole-gene callability.
- No MAF, evolutionary inference, statistical model, or resistance phenotype is computed at this stage.

## Share results

```bash
cd "$HOME/Documents/non_conventional_manuscript/plasmodium/"
zip -qr Pf22_Stage3_results.zip Pf22_Stage3_TechnicalQC_v1/results
```

Upload the ZIP for review and decision on final genotype and site eligibility.
