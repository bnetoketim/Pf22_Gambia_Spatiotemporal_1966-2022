# Pf22 Stage 8 — Pilot Model Robustness and Design Audit

## Purpose

This package reviews the Stage 7 *exploratory* models for the 22 nuclear target genes, without changing the authoritative `Pf22_TARGETS_1969.vcf.gz`, metadata, or earlier outputs. It does not assert selection, resistance, or causal temporal effects.

All 22 genes are represented in the panel summary. All 6,320 gene-ID-supported variant sites remain in the Stage 7 complete site register. However, only a subset was eligible for pilot fitting, and **only Stage 7 fitted `GT_recorded/PURE_GT` 2014–2022 models are subjected to leave-one-year and leave-one-region refitting in this Stage 8 package**. DP sensitivity and mixed-call models remain available in Stage 7 and are summarised here but *not* independently refitted by this R launcher.

The reference computations in `reference_results/` were calculated directly from the uploaded Stage 7 files using an independent Python `statsmodels` implementation. All 92 original recorded-GT pure-model temporal odds ratios were reproduced with no discrepancies using the reference implementation. The R launcher was written to reproduce the same logic using **base R**, without add-on packages; it was not executed in the authoring environment because R is unavailable. If its output differs, retain both files and report the discrepancy.

## Installation and execution on the user's Mac

Expected layout:
```
~/Documents/non_conventional_manuscript/plasmodium/
  Pf22_Stage7_AnalysisDesign_v1/results/
  Pf22_results_v2/
  Pf22_Stage8_ModelRobustness_v1/
    run_Pf22_Stage8.R
```

Commands:
```bash
cd "$HOME/Documents/non_conventional_manuscript/plasmodium/"
unzip -q "$HOME/Downloads/Pf22_Stage8_ModelRobustness_v1.zip"
Rscript Pf22_Stage8_ModelRobustness_v1/run_Pf22_Stage8.R
zip -qr Pf22_Stage8_results.zip Pf22_Stage8_ModelRobustness_v1/results
```

Do not run in HPC; it uses only the small Stage 7 TSVs and runs locally. No original VCF is read or modified. The default input directory is the manuscript directory above; optionally pass another root path to `Rscript` as its first argument.

## Produced outputs

- `01_leave_one_year_region_model_refits.tsv`: each recorded-GT/PURE_GT fitted model refit after omitting one of the eight sampled years or one of three model regions. Includes reasons for unusable refits.
- `02_per_variant_leaveout_stability.tsv`: site-specific counts of acceptable refits, direction consistency and large effect changes. This does **not** prove robustness to population structure, sequencing batch or measurement bias.
- `03_gene_panel_model_robustness_all22.tsv`: balanced 22-gene report covering all three depth scenarios and both genotype responses; zero-model genes appear explicitly.
- `04_K13_pilot_effects_uncurated.tsv`: K13 site-level results for audit, **not** mutation-level resistance evidence.
- `STAGE8_AUDIT_REPORT.txt`: input and refit checks.
- `figure_01_all22_primary_pilot_model_status.png/.pdf`: 22-gene overview using restrained navy and muted clay colours.

Additional two panel-wide reference figures are supplied in `figures/` along with the reference tables, independent of the client-side run.

## Interpretation safeguards

- Inclusion in a pilot model is not equivalent to suitability for manuscript conclusions.
- `GT_recorded/PURE_GT` excludes recorded mixed (`0/1`, `1/0`, phased equivalents) GTs. The inclusive carrier results are retained as sensitivity analyses.
- The Stage 7 2014–2022 pilots include three regions, but historical 1966–2022 cohorts have a different sampling design. Do not use these pilots to claim changes over the whole 56-year period.
- A model is flagged if low information remains after holdout, it does not converge, has near-boundary fitted probabilities, extreme coefficients, or other detectable issues. These are diagnostic conventions rather than a guarantee of valid inference.
- `n_large_effect_shift` means a difference in temporal log odds-ratio greater than `log(2)` from the original model. It does **not** mean the odds ratio itself doubled in every case. Direction checks near zero are naturally sensitive to small differences.
- A large Pearson dispersion (e.g. >2) is a diagnostic concern; this is an *exploratory* flag, not a validated universal cutoff.
- Stage 7 BH q-values were computed separately across scenario × outcome families; treating all those comparisons as independent biological discoveries is inappropriate.
- K13 polymorphisms are not automatically artemisinin-resistance markers. Mutation-level evidence curation is pending.
- CYTB is not included; PX1 E1023G was absent from the current parent VCF and not coded reference.

## Reference files

`reference_results/` contains independent reproducible summaries calculated from the Stage 7 ZIP uploaded by the user, including all 1,012 holdout refits. Its Python implementation is included in `scripts/compute_reference_stage8.py` for audit, but requires pandas, numpy and statsmodels. The **Mac execution path uses base R instead**.
