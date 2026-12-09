# Pf22 Stage 5 v2 — Comprehensive 22-Gene Variant Readiness

**This replaces the scope of Stage 5 v1.** The original Stage 5 computed detailed annual/year-region ALT-carrier summaries only for the 14 recovered PX1/NFS1 retained variants. Stage 5 v2 applies the same descriptive genotype definitions to **all 6,320 gene-ID-supported variants in all 22 nuclear targets**, including rare variants, and produces figures spanning all genes. K13 receives an additional gene-specific variant audit as a convenience, but all variants and genes use identical analytical rules.

## Run on your Mac

Your permanent working directory is:

```bash
cd "$HOME/Documents/non_conventional_manuscript/plasmodium/"
```

Unzip this package into that directory:

```bash
unzip -q "$HOME/Downloads/Pf22_Stage5_22Gene_v2.zip"
Rscript Pf22_Stage5_22Gene_v2/run_Pf22_Stage5_v2.R
```

**Prerequisites:** Rscript (base R only); `python3` with standard library. No special Python module, R package, HPC access, bgzip, or VCF index use is needed. The master BGZF VCF is read as gzip. Rscript automatically launches the Python audit and subsequently builds four PNG+PDF all-22-gene figures. No script modifies input data.

**Required existing directories relative to the manuscript root:**

- `Pf22_results_v2/Pf22_TARGETS_1969.vcf.gz`
- `Pf22_results_v2/Pf22_target_intervals.tsv`
- `Pf22_Stage1_QC_Metadata_v1/results/metadata_linked_1969.tsv`
- `Pf22_Stage4_DP_Sensitivity_v1/results/site_scenario_comparability.tsv.gz`
- `Pf22_Stage4_DP_Sensitivity_v1/results/candidate_site_year_region_descriptive.tsv.gz`
- `Pf22_Stage4_DP_Sensitivity_v1/results/gene_scenario_comparability.tsv`

If a required file is missing, the R launcher stops with its path rather than guessing.

## Output location

`Pf22_Stage5_22Gene_v2/results/`

| Output | Contents |
|---|---|
| `STAGE5_V2_ALL22_REPORT.txt` | Counts, audit checks, assumptions and warnings |
| `gene_scenario_readiness_all22.tsv` | All 22 genes × three scenarios; callability, candidates, zero-recent-call sites |
| `gene_consequence_breakdown_all22.tsv` | VCF gene-annotated consequence counts (includes sites without study ALT carriers) |
| `gene_consequence_study_ALT_seen_all22.tsv` | Consequence counts restricted to sites observed with ≥1 cohort ALT carrier |
| `all22_gene_variant_annotation_review.tsv.gz` | One row per 6,320 target-gene-supported sites, with consequence and annotation information |
| `all22_protein_altering_candidate_review.tsv` | Gene-unbiased queue of observed protein-changing candidate sites for external evidence curation |
| `K13_all_annotated_variants_QC.tsv` | All 87 K13 gene-supported VCF records; no automatic resistance assertion |
| `all22_site_global_carrier_descriptive.tsv.gz` | All 6,320 sites × three scenarios, whole cohort |
| `all22_site_era_carrier_descriptive.tsv.gz` | All sites × both diagnostic periods × three scenarios |
| `all22_site_annual_carrier_descriptive.tsv.gz` | All sites × 18 sampled years × three scenarios |
| `all22_site_year_region_carrier_descriptive.tsv.gz` | All sites × 33 observed year-region cells × three scenarios (625,680 rows) |
| `gene_year_GT_completeness_all22.tsv` | 22 genes × 18 years × three scenarios |
| `gene_year_region_GT_completeness_all22.tsv` | 22 genes × 33 sampled strata × three scenarios |
| `sample_gene_GT_callability_all22.tsv.gz` | 1,969 isolates × 22 genes, with GT and depth support |
| `sampling_year_region_all22.tsv` | Study sample distribution and small-cell flags |
| `input_file_sha256.tsv` | Input provenance hashes |

### Figures

1. `figure_01_sampling_year_region.{png,pdf}` — sample sizes across all study regions and years
2. `figure_02_candidate_comparability_all22.{png,pdf}` — 22 genes under recorded GT, DP≥5 and DP≥10
3. `figure_03_gene_year_callability_all22.{png,pdf}` — all 22 genes × 18 sampled years
4. `figure_04_variant_consequence_all22.{png,pdf}` — consequences for sites with ≥1 cohort ALT-carrier sample, all 22 genes

Palette: muted navy, deep teal, slate and restrained clay, with neutral backgrounds. Numeric labels and explicit legends supplement colour. **Figures here are QC diagnostics, not evidence of selection or resistance evolution.**

## Counting definitions and constraints

- Three scenarios: `GT_recorded`; `GT_DP5`; and `GT_DP10`. A genotype passes a DP scenario only when the per-call depth is recorded and meets that scenario's threshold.
- `0/0` or `0|0` = pure reference; `1/1` or `1|1` = pure ALT; `0/1`, `1/0`, phased equivalents = mixed. Missing GT remains missing. The source VCF was verified to be biallelic at each site.
- **Inclusive ALT-carrier proportion:** `(pure ALT + mixed) / total called genotypes`. **Pure-ALT sensitivity:** `pure ALT / (pure ALT + pure reference)`. These are sample-carrier proportions, **not haploid chromosome allele frequencies or MAF**. Both use actual called-genotype denominators, and Wilson 95% intervals are conditional on those observations.
- All 6,320 target-gene-ID-supported variant sites enter the descriptive outputs, including those with zero or <5 cohort ALT carriers. The other 1,691 interval-overlap VCF records are preserved in the master VCF, **not** assigned a target-gene identity without gene annotation support.
- ≥90% callable in both pre-2016/2016+ eras and ≥5 carriers are **illustrative comparability diagnostics**, not final eligibility rules. The year split is diagnostic, not prospectively defined.
- Aggregate genotype call rates average **site × sample observations**, not independent isolates or parasite read coverage. Annual ALT-carrier proportions are geographically unadjusted and may be confounded by sampling design.
- No GQ/RGQ equivalence, no hard filtering, no genotype mutation, no formal temporal tests. K13's resistance biology is important but **K13 mutation-specific clinical resistance status is NOT classified** by this dataset; curation against authoritative evidence is a separate step.
- CYTB is excluded from the agreed nuclear gene scope. Missing PX1 E1023G is not treated as reference and is omitted from source-dependent allele calculations pending comparison to Martha's data.

## Validation

The Python engine was run against the actual uploaded BGZF VCF and input tables. It successfully reconciled all 6,320 sites across all three scenarios with Stage 4, checked all 52,965 Stage4 candidate-site year-region rows, reproduced all 726 Stage1 gene × year-region recorded-GT callability rows, and reproduced Stage5 v1's 84 retained-marker era-scenario count rows. See `INDEPENDENT_VALIDATION.txt` and `reference_outputs/STAGE5_V2_ALL22_REPORT.txt`.

**R limitation:** Rscript is not installed in the analysis container, so the R orchestration and base-R plot rendering are supplied but have not been run here. The `reference_outputs/` contains complete verified tables and independently plotted PNG/PDF previews generated with Matplotlib from the same results. If you get an R error, share the console text for correction; no source VCF needs to be modified.

## Send outputs back

```bash
cd "$HOME/Documents/non_conventional_manuscript/plasmodium/"
zip -qr Pf22_Stage5_v2_results.zip Pf22_Stage5_22Gene_v2/results
```

Upload `Pf22_Stage5_v2_results.zip`. Keep Stage 5 v1 in place for audit/history; use Stage 5 v2 for the manuscript's complete 22-gene readiness assessment.
