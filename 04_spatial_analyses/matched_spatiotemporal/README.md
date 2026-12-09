# Stage 12: All-22-gene matched-region spatiotemporal pilot

**Status:** Completed, reproducible *exploratory* analysis. **Not** a freeze of final SNP eligibility, resistance phenotype, or evolutionary selection test.

This analysis uses the original Stage 5 v2 *variant-site* genotype counts, cross-validated by Stage 11. Its goals are to develop more defensible geographic comparisons after documenting the 2016 ascertainment discontinuity, while preserving every one of the 6,320 gene-ID-supported sites across 22 nuclear genes.

## Two study designs

1. **2019, between-region:** Central River (n=65), Lower River (n=25), North Bank (n=19), Upper River (n=366), Western (n=107); total 582 isolates. A conditional 2×5 heterogeneity test compares proportions of pure-ALT versus pure-REF genotype categories among five regions. A secondary definition includes mixed GT among ALT carriers.
2. **2019 versus 2022, within shared regions:** Central River (2019 n=65, 2022 n=47), Upper River (366,118), Western (107,174). Totals 2019=538, 2022=339, n=877 from three shared regions. Conditional 2×2×3 (Mantel–Haenszel-type) test fixes the within-region margins. Lower River and North Bank are **not** included in the year contrast because they lack 2022 sampling, but their 2019 data are kept in the separate spatial comparison and source tables.

Three GT scenarios are analysed: recorded, DP≥5 and DP≥10. **PURE** analyses exclude mixed calls and compare pure-ALT against pure-REF, rather than claiming true haploid allele frequency. **CARRIER** sensitivity analyses include mixed calls with ALT carriers.

## Transparent provisional eligibility

For each analysis, require a GT call proportion ≥80% in **every relevant region–year cell**, at least 10 outcome-eligible genotypes per cell, at least 5 ALT-positive and 5 ALT-negative observations overall. This is a **trial screen**, distinct from earlier ≥90% cross-era QC, not a final eligibility filter. All variants—including no-call and rare sites—remain in the complete registry with documented non-test reasons.

Conditional Monte Carlo tests use 9,999 seeded hypergeometric samples and compute `p=(1+number of simulated statistics >= observed)/(1+9999)`. BH-adjusted q values are computed **separately within each analysis × depth scenario × genotype definition** among eligible sites. P-values are exploratory, rely on conditional exchangeability, are subject to multiple linked polymorphisms and may be confounded by unknown source-callset and sample population structure.

The 2019/2022 standardized proportion difference uses **fixed pooled region sampling weights of 112:484:281** for Central River:Upper River:Western. The reported approximate 95% CI is the independent-binomial plug-in interval **without cluster/relatedness adjustment**, intended only for exploratory visualization; it is not a confirmatory CI.

## Reproduce

The relevant Stage 5 aggregated input is included, allowing the package to run independently without re-reading the original large VCF. Install Python packages if needed:

```bash
python3 -m pip install --user numpy pandas matplotlib
```

Unzip the package, then run:

```bash
python3 Pf22_Stage12_MatchedGeoTemporal_v1/run_stage12.py
```

This regenerates the seven result files and three figures (PNG and PDF), requiring no additional downloaded data. For a faster script smoke test, run with `--draws 999`, **noting that the p-values and BH decisions will differ from the 9,999-draw reference outputs.**

## Principal outputs

- `results/01_all22_site_comparability_registry.tsv` — all 6,320 sites under three depth scenarios, with six-cell and five-region callability and test-eligibility reasons.
- `results/02_matched_2019_2022_conditional_temporal_tests.tsv` — every site and scenario, both mixed-GT definitions, including standardized proportions, region-adjusted descriptive OR, conditional p and exploratory BH q where eligible.
- `results/03_2019_five_region_conditional_tests.tsv` — five-region heterogeneity test and regional proportion ranges for every site and scenario, both definitions.
- `results/04_gene_summary_all22.tsv` — 22-gene readiness and exploratory multiple-testing tally.
- `results/05_2019_2022_strata_all22.tsv.gz` — complete aggregated source counts, traceable to Stage 5.
- `results/06_K13_all_variant_temporal_sensitivity.tsv` — entire K13 time-comparison subset for detailed diagnostic review; **not a primary marker-only analysis**.
- `results/STAGE12_REPORT.txt` — design, limitations and totals.
- `figures/*` — restrained-colour figure-ready PNG and PDF visual summaries (not resistance figures).

## What this stage cannot establish

- The actual per-isolate upstream release/sequencing batch remains **unresolved** in Stage 11. Matching sampling regions and years does **not** make datasets technically exchangeable.
- Source genotype calls contain mixed diploid-coded fields in a haploid parasite context; two reporting definitions do **not** resolve multiplicity of infection or clone-level allele frequency.
- LD, parasite relatedness, global population structure and variant-calling differences are not addressed by conditional tables.
- The variant-enriched VCF does not give genome-wide callable invariant positions. Do not calculate nucleotide diversity, true haplotypic gene diversity, Tajima's D or FST from these site counts alone.
- No mutation is classified as validated artemisinin or partner-drug resistance because of a low q value. K13 requires mutation-specific evidence curation.

**Interpretation:** This stage improves *comparative design* relative to pooled historical regressions. It is not final evidence that a variant changed under selection, conferred resistance, or changed because of treatment policy.
