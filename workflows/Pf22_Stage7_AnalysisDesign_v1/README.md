# Pf22 Stage 7 v1 — comprehensive analysis register and exploratory modelling feasibility

This is a *provisional statistical design pilot*, not a definitive freeze of variants and not an inference of drug resistance or natural selection. **All 22 nuclear genes and all 6,320 gene-ID-supported sites are retained in the analysis register across the three genotype-depth scenarios**. The existing master VCF and Stages 1–6 remain unchanged. CYTB is outside the study scope, and PX1 E1023G is absent and never imputed reference.

## Input directory

Use the permanent working directory:

`$HOME/Documents/non_conventional_manuscript/plasmodium/`

The following files are required under it:

- `Pf22_Stage5_22Gene_v2/results/all22_site_year_region_carrier_descriptive.tsv.gz`
- `Pf22_Stage6_PanelReadiness_v1/results/Pf22_site_readiness_all22.tsv`
- `Pf22_Stage6_PanelReadiness_v1/results/Pf22_gene_readiness_all22.tsv`
- `Pf22_results_v2/Pf22_study_samples_1969.txt`

You already generated these in Stages 5–6. The engine aborts if they are missing or counts do not reconcile. `build_stage7.py` depends only on Python 3's standard library; model fitting requires base R but no additional R packages.

## Run on Mac

```bash
cd "$HOME/Documents/non_conventional_manuscript/plasmodium/"
unzip -q "$HOME/Downloads/Pf22_Stage7_AnalysisDesign_v1.zip"
Rscript Pf22_Stage7_AnalysisDesign_v1/run_Pf22_Stage7.R
# Or: bash Pf22_Stage7_AnalysisDesign_v1/run_Pf22_Stage7.sh
```

Outputs are under `Pf22_Stage7_AnalysisDesign_v1/results/`.

If you encounter an R error, you can run only the fully tested *design/counting* part using:

```bash
python3 Pf22_Stage7_AnalysisDesign_v1/build_stage7.py
```

Then share the log; **do not substitute unreviewed significance results for a failed run**.

## Expected Stage 7 outputs

- `01_full_22gene_analysis_register.tsv` — 18,960 site × scenario rows, includes *every* gene-supported site, genotype callability, old/new coverage category, modern sampling metrics, and two pilot model gates. All rows are labelled `NOT_FINAL` and `NOT_CURATED`.
- `02_gene_model_feasibility_all22.tsv` — 22 genes × 3 scenario summaries (including 0 feasible sites, which is not exclusion of that gene).
- `03_model_strata_modern_2014_2022.tsv` — aggregate counts for model-eligible sites in repeat-sampled regions; only an exploratory design subset.
- `04_model_strata_2019_region.tsv` — within-one-year regional pilot input, avoiding year–region confounding in the comparison.
- `05_input_checksums.tsv` — input provenance.
- `06_pilot_2014_2022_adjusted_temporal_models.tsv` — region-adjusted exploratory binomial temporal models, **if the R stage completes**.
- `07_pilot_2019_regional_heterogeneity.tsv` — same-year exploratory region heterogeneity models, **if the R stage completes**.
- `STAGE7_DESIGN_REPORT.txt` and `STAGE7_PILOT_MODEL_REPORT.txt` — checkable reports.

Mature-colour previews of the 22-gene design summaries are included in `reference_previews/`. These images reflect the reference datasets, not your subsequent local model results.

## Analytic design principles

1. **No final genotype or SNP exclusions have been adopted.** Both pre-2016 and 2016+ are diagnostic eras, not biological categories.
2. Preserve all 1,969 isolates in the **master** dataset and historical (1966–2022) descriptive tables. Historical year–region confounding prevents naïve modelling of region and year as independent across the full 56-year span.
3. A separate **provisional 2014–2022** model checks within-year/region coverage. This is **not** a replacement for 1966–2022 descriptive summaries.
4. Pilot feasibility gate: recorded GT call rate at least 70% among 2014–2022 cohort at this site and depth scenario; at least three calendar years with ≥10 pure GTs; at least two regions each with ≥10 pure GTs in two or more years; ≥100 pure GT calls in modern samples; at least 10 pure ALT-only and 10 pure REF-only genotype observations. These are cautious modelling feasibility choices, **not validated QC thresholds**.
5. The 2019-only regional feasibility gate: at least three regions with ≥10 pure GT calls, ≥10 ALT-only and ≥10 REF-only calls across regions, and ≥70% recorded GT call rate in the 2019 sampling cohort. 2019 was selected because this year has samples from all five metadata regions.
6. A pure-genotype pilot fit models ALT-only (`1/1`, phased equivalents) versus REF-only (`0/0`, phased equivalents) and explicitly **excludes** mixed genotypes from its denominator. The ALT-carrier sensitivity counts ALT-only plus mixed as carriers. Neither treats diploid-looking GT fields as evidence of actual diploid parasites or estimates a validated haploid AF.
7. Fit pooled binomial site-level models, treating observations as independent and **not** incorporating ancestry, clonality, study batch or population structure. Coefficients, confidence intervals, likelihood-ratio p values and BH q values are *exploratory feasibility diagnostics only*. Do not publish them as formal selection evidence. Model failures and separation risk are flagged, not assigned 0 or p=1.
8. DP ≥5 and DP ≥10 are sensitivity analyses, not proven superior filters. GQ and RGQ are kept distinct; there is no unvalidated combined quality threshold.
9. No resistance label is assigned by computational position alone. K13 evidence must be curated variant by variant with authoritative sources. All 22 genes receive equivalent core analysis.

## Before Stage 8 / final modelling

Review site-by-year missingness and its possible source/batch causes, compare mixed-call treatment, check genotype quality and sample ancestry, choose an agreed marker-level QC strategy, curate individual resistance markers, and document analysis-family multiplicity and sensitivity reporting. The present statistical pilot is *not* a frozen confirmatory analysis. If too few sites can support a temporal or regional model for a gene, retain that gene in the descriptive and evolutionary analysis rather than silently excluding it.
