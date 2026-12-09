# Pf22 Stage 4 — depth and variant-carrier sensitivity, no permanent exclusions

**Scope:** 22 nuclear target genes in 1,969 Gambian *P. falciparum* study isolates (1966–2022). This stage is a diagnostic, NOT final allele-frequency analysis, NOT proof of treatment resistance, and NOT a frozen SNP list.

## Run on Mac

Keep the package as a direct child of the established manuscript directory. The following four inputs must already exist:

- `Pf22_results_v2/Pf22_TARGETS_1969.vcf.gz`
- `Pf22_Stage1_QC_Metadata_v1/results/metadata_linked_1969.tsv`
- `Pf22_Stage3_TechnicalQC_v1/results/all_gene_sites_ascertainment_classes.tsv`
- `Pf22_Stage3_TechnicalQC_v1/results/candidate_site_era_genotype_quality.tsv`

From Terminal:

```bash
cd "$HOME/Documents/non_conventional_manuscript/plasmodium/"
unzip -q "$HOME/Downloads/Pf22_Stage4_DP_Sensitivity_v1.zip"
Rscript Pf22_Stage4_DP_Sensitivity_v1/run_Pf22_Stage4.R
```

Requires **base R** and **Python 3 standard library**. No external R or Python packages are required. The Python core was executed against the actual uploaded 41 MB VCF and cross-validated against the Stage 3 site/era counts. The R launcher was written to match the successful Stage 3 launcher but could not be executed in the assistant environment because `Rscript` was not installed there.

## Key analytic definitions

- **GT_recorded**: nonmissing GT in any FORMAT field; a missing GT remains missing even if AD/DP is available.
- **GT_DP5**: nonmissing GT with recorded per-sample `DP >= 5`.
- **GT_DP10**: nonmissing GT with recorded `DP >= 10`.
- **ALT carrier**: per-sample GT `1/1`, `1|1`, `0/1`, `0|1` (and reverse phased versions), **not a haploid ALT allele count**.
- **Mixed**: `0/1` and phased equivalent; report separately. A `0/1` is not automatically evidence of a single diploid parasite because *P. falciparum* blood-stage infection is haploid and mixed infection/variant caller ploidy choices complicate the meaning.
- **Inclusive carrier prevalence**: `(pure ALT + mixed) / (pure REF + pure ALT + mixed)` among qualifying genotypes in each group.
- **Excluding mixed prevalence**: `pure ALT / (pure REF + pure ALT)` in the same group; report both because handling of mixed is unresolved.
- **Both-era 90%**: 90% of all 765 pre-2016 and 1,204 2016+ samples have qualifying genotype calls **at each site**. This is only a comparability sensitivity cutoff, not an inferential claim.
- **Five or more carriers**: at least five called ALT-carrier GTs in the full cohort within the scenario. Illustrative threshold, not the primary policy.

The `n_missing_or_excluded` column combines true missing GT with calls excluded by a sensitivity DP requirement; they are **not** biologically or technically identical. It must not be interpreted as the number of sequencing failures.

No site or individual is deleted, and the source VCF and indexes are never modified. `GQ` and `RGQ` remain separate technical measures from Stage 3 and are deliberately **not** combined into an unvalidated quality threshold here.

## Files under `results/`

- `STAGE4_DIAGNOSTIC_REPORT.txt`: validated counts and interpretation caveats.
- `scenario_overview.tsv`: retention of gene-supported sites under three scenarios.
- `gene_scenario_comparability.tsv`: retention by each of the 22 genes.
- `site_scenario_comparability.tsv.gz`: all 6,320 supported sites, all 3 scenarios and both diagnostic eras, including denominator metrics.
- `candidate_site_year_region_descriptive.tsv.gz`: for the 535 raw GT candidate sites, 33 observed year-region groups and three scenarios, separately reports denominator, missing/excluded, pure ALT, pure REF, mixed, inclusive/exclusion carrier prevalence, and small denominator flags. **These are descriptive unadjusted proportions, not final AF, MAF, OR, p-values or time trends.**
- `sample_depth_support_1969.tsv`: each isolate's number of gene-supported site calls under the three scenarios, with year and region.
- `figure_DP_sensitivity_by_gene_mature.png/.pdf` and `figure_candidate_site_retention_mature.png/.pdf`: restrained navy, teal and muted clay figures (exploratory QC only).

## What to upload next

```bash
cd "$HOME/Documents/non_conventional_manuscript/plasmodium/"
zip -qr Pf22_Stage4_results.zip Pf22_Stage4_DP_Sensitivity_v1/results
```

Upload `Pf22_Stage4_results.zip` here. The subsequent step is to agree on a **documented** genotype/site QC policy, clarify whether early/recent missingness is a source or sequencing artifact, and freeze reproducible primary plus sensitivity analysis sets **without removing the unchanged 8,011-row VCF**.

The notebook-ready reference result tables included separately under `reference_outputs/` were generated from the user's uploaded master VCF and metadata-linked records; the user-run `results/` folder should match these outputs. 
