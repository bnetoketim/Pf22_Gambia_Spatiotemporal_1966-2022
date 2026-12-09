# Pf22 Stage 9 v1 — 22-gene historical descriptive atlas and robustness synthesis

## Purpose

Provide one coherent, reproducible **22-gene** account of the recorded 1966–2022 genotype evidence, while integrating the Stage 7 exploratory temporal models and Stage 8 leave-one-year/region refits. The outputs **do not establish antimalarial resistance, selection or causal temporal change**. The indexed master VCF remains unchanged.

## Inputs and fixed manuscript working directory

All commands below run on the user's Mac; there is **no HPC step**.

```bash
cd "$HOME/Documents/non_conventional_manuscript/plasmodium/"
unzip -q "$HOME/Downloads/Pf22_Stage9_Historical_Robustness_v1.zip"
python3 Pf22_Stage9_Historical_Robustness_v1/run_stage9.py
```

The standard-library-only script expects the following already generated inputs, all relative to that manuscript directory:

- `Pf22_Stage5_22Gene_v2/results/all22_site_annual_carrier_descriptive.tsv.gz`
- `Pf22_Stage5_22Gene_v2/results/all22_site_global_carrier_descriptive.tsv.gz`
- `Pf22_Stage7_AnalysisDesign_v1/results/06_pilot_2014_2022_adjusted_temporal_models.tsv`
- `Pf22_Stage8_ModelRobustness_v1/results/01_leave_one_year_region_model_refits.tsv`
- `Pf22_Stage8_ModelRobustness_v1/results/02_per_variant_leaveout_stability.tsv`

The program verifies 22 target gene identifiers, 6,320 gene-supported sites, 18 years, 3 depth scenarios, 113 attempted primary models, 92 fitted models and 1,012 Stage 8 refits. It **stops with an error** rather than fabricating missing input files. To choose an alternative working root, supply `--root /path/to/plasmodium`. The report records SHA-256 hashes of every source table.

For optional re-rendering of figures, install `matplotlib` and `numpy` into a suitable Python environment if they are not already installed, then run:

```bash
python3 Pf22_Stage9_Historical_Robustness_v1/render_figures.py
```

Pre-rendered PNGs are included in `results/`, so neither `matplotlib` nor `numpy` is necessary to obtain the tables or inspect the figures.

## Outputs

| Filename | Content |
| --- | --- |
| `01_all22_annual_variant_carrier_intervals.tsv.gz` | Every gene-supported site × all 18 sampled years × 3 depth scenarios; **341,280 rows**, with individual called denominators, pure-reference, pure-ALT and mixed GT counts and separate Wilson 95% intervals for pure ALT fraction and inclusive carrier fraction |
| `02_all22_gene_year_ascertainment.tsv` | Every gene × sampled year × scenario; **1,188 rows** with number of site records callable, detected with ALT and aggregated GT completeness |
| `03_all22_temporal_pilot_quasiWald_and_leaveout.tsv` | All 113 attempted primary recorded-GT pure-GT 2014–2022 pilots; original coefficients, exploratory dispersion-adjusted quasi-Wald checks, and both omission-stability checks |
| `04_K13_pilot_quasiWald_uncurated.tsv` | K13-only subset for independent review; **not** evidence-based mutation-classification |
| `05_22gene_model_synthesis.tsv` | 22-gene view of temporal feasibility, dispersion and hold-out stability |
| `figure_01_all22_gene_year_recorded_GT_callability.png` | 22 genes × 18 years; recorded GT call completeness, with muted scientific palette |
| `figure_02_all22_model_feasibility_and_stability.png` | 22 genes; attempted vs fitted vs doubly stable pilot models, muted scientific palette |
| `STAGE9_REPORT.txt` | Audit statistics, caveats, input SHA-256 provenance |

## Definitions

**Genotype denominator:** Among the 1,969 study isolates, each site/year denominator is the number of isolates with a usable genotype under the stated recorded/DP scenario, not the original cohort size and never source-wide `INFO/AF`.

**Pure ALT fraction:** `n_alt_only / (n_alt_only + n_ref_only)`; mixed genotypes are omitted. This is an **isolate-level pure-ALT proportion**, not a haploid copy-based allele frequency or an estimate of artemisinin resistance.

**Inclusive carrier fraction:** `(n_alt_only + n_mixed) / n_called`; sensitivity only, not haploid alternate-allele frequency.

**Confidence intervals:** Conventional Wilson binomial intervals on descriptive isolate fractions; independent-observation assumptions may be violated, and intervals do not account for population structure, genotype errors or linked SNPs. A group with no callable genotypes has blank fractions and blank intervals, **not zero**.

**Site-level callability flags:** `NO_GENOTYPES`, `SMALL_DENOM` (pure-called <10), `LOW_CALLABILITY` (recorded n_called/n_samples <0.90) and `DESCRIPTIVE`. These are **presentation cautions**, not final exclusion criteria. Year × region summaries from Stage 5 remain separately available for any geographically stratified interpretation.

**Quasi-Wald sensitivity:** For the 92 previously fitted Stage 7 primary 2014–2022 models, reuse beta and original SE, multiply SE by `sqrt(max(1,Pearson dispersion))`, compute two-sided Student-t p-values with approximate residual `df = fitted year–region strata - (fitted regions + 1)` and 95% intervals. The residual dispersion is **estimated from the existing model**, and no new full variance model or genotype quality rule is fitted. This is a **rough sensitivity diagnostic**, not a substitute for a properly specified confirmatory quasi-/beta-binomial, hierarchical, or cluster-aware model with batch/population structure where feasible.

**Exploratory BH family:** All 113 attempted primary `GT_recorded/PURE_GT` temporal sites form the comparison family, with non-fitted models assigned p=1 for adjustment. The adjusted q-values should **not** be treated as confirmatory evidence; 113 candidates were previously selected for feasibility and SNP dependence remains.

**Strong omission check:** Both leave-one-year and leave-one-region refits must all succeed, preserve coefficient direction and avoid a shift exceeding `log(2)` in the original temporal log-odds coefficient. This is intentionally stringent and is *not* the definition of a validated association.

## Scientific interpretation and next actions

1. Preserve all 22 genes and all 6,320 gene-ID supported sites as the descriptive analysis register; do not throw away a gene with sparse modern-site calls (e.g. CLAG3.2).
2. Do not present 1966–2022 time-series plots as regional-independent evolutionary trends when early years and regions are confounded.
3. Trace **why 2,330 gene-annotated variants have no genotype calls in 2016-onward samples**. Evaluate the source VCF's calling provenance, possible reference-confidence blocks, technical batch effects, and available genome-wide callability before interpreting temporal variant presence/absence.
4. Evaluate explicit GQ vs RGQ, DP, mixed calls and analytic hypothesis families before final model freezing. The 113 pilots are restricted-period exploratory feasibility checks.
5. Curate K13 and other resistance mutations **by exact allele** using current evidence sources, preserving `NOT_CURATED` until verified. Do not use gene name or SNP frequency alone as resistance evidence.
6. Preserve PX1 E1023G as unresolved and absent from this source callset; do not code absent sites as 0/0. CYTB remains outside the 22-gene study.

## Independent test status

The entire **Python** Stage 9 program was executed against the actual uploaded Stage 5 v2, Stage 7 and Stage 8 result tables. Assertions passed for all 341,280 annual rows, all 1,188 gene-year rows, 22 genes, 6,320 sites, 113 attempts and all 1,012 hold-out refits. The Student-t implementation was independently compared against `scipy.stats.t.sf` and `.ppf` on a 63-point numerical grid. Both supplied PNG figures were rendered from the produced tables using matplotlib and visually inspected. No R/SLURM code is needed in this package.
