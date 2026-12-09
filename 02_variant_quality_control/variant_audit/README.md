# Pf22 Stage 2: genotype ascertainment and technical-QC diagnostics

**Scientific scope:** independent, unfiltered diagnostic of the 22-gene, 1,969-sample master VCF. Not final variant exclusion, allele frequency, temporal model or population-genetic inference.

## Input layout on Mac

Set the working directory to:

`~/Documents/non_conventional_manuscript/plasmodium/`

The script expects:

- `Pf22_results_v2/Pf22_TARGETS_1969.vcf.gz`
- `Pf22_results_v2/Pf22_target_intervals.tsv`
- `Pf22_Stage1_QC_Metadata_v1/results/metadata_linked_1969.tsv`
- `Pf22_Stage1_QC_Metadata_v1/results/variant_qc_verified.tsv`
- `Pf22_Stage1_QC_Metadata_v1/results/sample_qc_1969.tsv`

**Important:** The Stage 1 folder and results should remain in the same place. The raw `metadata.xlsx` is not needed again for this stage because Stage 1 already validated its join.

## Run

On your Mac Terminal:

```bash
cd "$HOME/Documents/non_conventional_manuscript/plasmodium/"
unzip -q "$HOME/Downloads/Pf22_Stage2_Audit_v1.zip"
Rscript Pf22_Stage2_Audit_v1/run_Pf22_Stage2.R
```

Uses R base graphics and a Python 3 standard-library VCF engine; no external R or Python packages required. It streams the 41MB BGZF VCF without loading every genotype into R. No input files are altered.

If you prefer to run the engine without R, use:

```bash
python3 Pf22_Stage2_Audit_v1/audit_pf22_stage2.py \
  --vcf Pf22_results_v2/Pf22_TARGETS_1969.vcf.gz \
  --metadata Pf22_Stage1_QC_Metadata_v1/results/metadata_linked_1969.tsv \
  --catalogue Pf22_Stage1_QC_Metadata_v1/results/variant_qc_verified.tsv \
  --sample-qc Pf22_Stage1_QC_Metadata_v1/results/sample_qc_1969.tsv \
  --outdir Pf22_Stage2_Audit_v1/results
```

## Outputs in `Pf22_Stage2_Audit_v1/results/`

- `STAGE2_DIAGNOSTIC_REPORT.txt`: source validation, sample counts, diagnostic findings and methodological cautions.
- `gene_site_year_callability.tsv.gz`: per-year GT called/missing, ALT-carrier sample counts and mixed GT for all 6,320 gene-ID-supported sites. For use in testing site-level ascertainment (not final AF).
- `gene_site_era_sensitivity.tsv`: per-site GT callability and ALT carriers before and from 2016 onward; 80/90/95% sensitivity flags.
- `gene_era_sensitivity_summary.tsv`: how many sites per gene remain cross-era comparable under exploratory thresholds.
- `polymorphic_candidate_technical_QC.tsv`: depth, GQ, RGQ and AD availability/threshold summaries for the gene-annotated variants with at least five ALT-carrier calls. 0/1 remains MIXED.
- `year_weighted_GT_completeness.tsv`, `sample_counts_by_year_region.tsv`: sampling and completeness context.
- `figure_GT_completeness_by_year.png`, `figure_gene_site_comparability.png`: diagnostic plots.
- `R_sessionInfo.txt`: reproducibility information.

## Interpretation before modelling

1. The **2016 split was inferred from observed callability**, and is only a **diagnostic comparison**, not a defined prospective study phase.
2. An absent variant record is **not** a callable reference genotype. The unresolved PX1 E1023G is not imputed.
3. GQ and RGQ are different FORMAT fields. Do not equate them or discard calls solely because one is absent.
4. The study VCF contains diploid-coded GT values despite blood-stage *P. falciparum* being primarily haploid; retain 0/1 as a separate MIXED category pending agreed biological and statistical interpretation.
5. `ALT-carrier` is the number of sample genotypes containing ALT, not allele counts or AF.
6. A 90% cross-era callability threshold would eliminate some target-gene information, especially CLAG3.2. No threshold is selected by this audit.
7. Year and region are correlated because the sampling design is unbalanced (many region/year cells are empty). Regional and temporal effects cannot be assumed independent.
8. All 1,969 samples and 8,011 variant records remain untouched in the master VCF. CYTB is excluded from nuclear scope.

## Suggested next handoff

```bash
cd "$HOME/Documents/non_conventional_manuscript/plasmodium/"
zip -qr Pf22_Stage2_results.zip Pf22_Stage2_Audit_v1/results
```

Upload that results ZIP to inspect candidate analytical panels, sample quality policies, DP/GQ thresholds and the appropriate models without prespecifying them after data collection.

## Independently computed results included

The package includes `verified_reference_outputs/` generated in this review against the uploaded `Pf22_results_v2.zip` and the Stage 1 metadata-linked outputs. These give an immediate reference for the expected Python outputs; rerunning locally should reproduce their data exactly, barring differences in text line endings. The R launcher also creates the diagnostic plots in `results/`.
