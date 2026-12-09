# Pf22 Stage 6 — 22-gene analysis-readiness matrix and evidence-curation queue

This step extends **Stage 5 v2**, not the superseded PX1/NFS1-only Stage 5 v1. Its purpose is to identify which specific gene-annotated variants have adequate descriptive coverage for future cross-time and cross-region comparisons, while documenting variants that are rare, incompletely called, or absent from one diagnostic era. No variant is deleted and no resistance phenotype or temporal association is inferred.

## Run on your Mac

Place the package folder in the established manuscript directory:

```
$HOME/Documents/non_conventional_manuscript/plasmodium/Pf22_Stage6_PanelReadiness_v1/
```

The script expects the existing Stage 5 v2 result tables at:

```
$HOME/Documents/non_conventional_manuscript/plasmodium/Pf22_Stage5_22Gene_v2/results/
```

In Terminal:

```bash
cd "$HOME/Documents/non_conventional_manuscript/plasmodium/"
Rscript Pf22_Stage6_PanelReadiness_v1/run_Pf22_Stage6.R
```

Alternative tested launcher, no R required:

```bash
bash Pf22_Stage6_PanelReadiness_v1/run_Pf22_Stage6.sh
```

Only `python3` from the standard library is required. This workflow never accesses or modifies the large VCF. It reads the detailed Stage 5 v2 tables already computed from that VCF. The included `reference_results/` were generated from the exact Stage 5 v2 ZIP uploaded for independent review on 21 November 2026. The bash/Python path was tested in the analysis environment; the base-R launcher is supplied for convenience and should be tested on your Mac.

Outputs are written to `Pf22_Stage6_PanelReadiness_v1/results/` (a separate folder). Keep the previously generated files as immutable provenance.

## Results and interpretation

- `Pf22_site_readiness_all22.tsv`: one row per gene-annotated variant x each of the three scenarios (18,960 rows). Contains exact called/missing/ALT-only/mixed/carrier counts, per-era call rates, and number of years/regions/cells with adequate callable denominators.
- `Pf22_gene_readiness_all22.tsv`: all 22 genes x 3 scenarios (66 rows), with counts of sites in each **exploratory** comparability category.
- `Pf22_top10_variants_per_gene_DESCRIPTIVE.tsv`: equally treats the 22 genes; top 10 recorded-GT ALT-carrier variants within each gene (220 rows), **not an evidence-ranked resistance-marker shortlist**.
- `Pf22_variant_evidence_curation_queue_all22.tsv`: all 6,320 sites with effect, amino-acid-change annotation, genotype totals, and **unassigned** fields for mutation-level literature/WHO evidence and reviewer assessment. No gene association is automatically translated into a mutation resistance status.
- `Pf22_sampling_design_strata.tsv`: 33 observed year-region sampling groups and availability of regional overlap within years.
- `STAGE6_READINESS_REPORT.txt`: input hashes, validation results, and diagnostic counts.

## Classifications are diagnostic only

A site is classified per scenario using call rates in the 765 samples collected **before 2016** and the 1,204 collected **2016 onward**, with a *descriptive diagnostic* of >=90% called in each era and >=5 ALT-carrier calls across the full cohort. These are not final site-inclusion or genotype-quality criteria, and the 2016 boundary is not a study-design sampling period.

- `TWO_ERA_90PCT_AND_GE5_ALT`: >=90% called in each era and >=5 ALT carriers overall.
- `TWO_ERA_90PCT_RARE_ALT`: >=90% called in each era and 1-4 ALT carriers.
- `TWO_ERA_90PCT_NO_ALT_OBSERVED`: >=90% called in each era but no study ALT carriers.
- `ZERO_CALLS_IN_ONE_ERA`: no genotype calls in at least one era, regardless of observed ALT elsewhere.
- `UNEQUAL_OR_LOW_ERA_CALLABILITY`: any other callability pattern.

`GT_recorded` includes all nonmissing GT. `GT_DP5` and `GT_DP10` additionally require genotype depth >=5 or >=10, respectively. A mixed 0/1 GT contributes to the inclusive *sample-carrier* count; this is **not** a haploid allele count. Results are descriptive and conditional on called genotypes. Site `FILTER=PASS` does not guarantee high genotype-level confidence. GQ and RGQ are not treated as equivalent. An uncalled sample or unobserved VCF variant record must never be recoded as reference. An analysis-specific genotype-quality policy will require scientific review.

Because calendar year and geographical region are not balanced, site callability across both eras is necessary but **not sufficient** for a defensible year- or region-adjusted hypothesis test. The table shows years/regions with at least 10 called samples per site and how many years have at least two represented regions. These are feasibility flags rather than an automatic licence for multivariable regression. Rare variants can still be described without forcing unstable p-values.

## WHO evidence curation

For validated/candidate/potential resistance-marker status, consult the WHO **Compendium of molecular markers for antimalarial drug resistance** published on 21 October 2026: https://www.who.int/tools/compendium-of-molecular-markers-for-antimalarial-drug-resistance and its full evidence tables. Curation is mutation-specific and drug-specific. K13 is an established resistance-associated gene, but the existence of a K13 variant, including K189T, does not by itself establish artemisinin partial resistance. Other genes must also be assessed, retaining evidence uncertainty rather than declaring every substitution a marker.

## Next analytical decision (not automated)

After reviewing this package and appropriate evidence, define a transparent primary genotype policy (recorded GT vs depth plus quality annotations; treatment of mixed calls), predefine per-site observation and power requirements, and choose a statistical modelling strategy that addresses region-year confounding. Then build a separate frozen model-input dataset, preserving the 8,011-site study VCF and the full 22-gene catalogue unchanged.
