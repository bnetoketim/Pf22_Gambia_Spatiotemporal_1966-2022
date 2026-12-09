# Stage 15 — genome-wide exploratory PCA review

Evidence: the uploaded `Pf22_Stage15_reports.tar.gz` (Topato job 124648, completed 21 Nov 2026, 00:06:55), and metadata and public-release crosswalk in the original Stage 15 ZIP. No genotype-level reanalysis was performed locally. All four PCA panels computed under DP5, 100-kb LD pruning r²=0.2; the archive does not contain LD01 or recorded-GT sensitivity results. The GRM binaries are absent; variance explained was checked against the reported trace, not independently recomputed from genotypes.

## Presentation figures
- `presentation_figures/all_years_full_and_central`: historical-first figure. Full score range plus explicitly cropped central view of identical scores (no sample removal). All historical strata retained. 303 historical, 1,589 contemporary isolates. Use as exploratory context, not proof of ancestry or ACT selection.
- `presentation_figures/00_four_cohort_PCA`: four separate fits; axes are not comparable directly across panels.
- `presentation_figures/2019_five_regions_full_and_central`, `2019_2022_matched_full_and_central`, `contemporary_full_and_central`: full and central views.
- `presentation_figures/06_matched_regions_facets`: each matched region on common axes for that cohort.
- `presentation_figures/05_score_concentration_callability`: technical backup. Top-ten squared eigenvector score fractions are descriptive concentration measures, not proportions of genome-wide variance or formal outlier tests. In 2019, 95.45% of PC1 and 90.66% of PC2 squared scores are contributed by their respective ten largest absolute scores. Those sets need not be identical. Do not remove these samples based solely on this diagnostic.
- `atlas/`: 33 original Stage 15 figure layouts covering year, region, year–region, PC2–PC3, scree, callability and regional facets. A 2019-only year plot is included for completeness but is not scientifically informative about time. Each figure is exported in PNG/PDF/SVG.

## Findings and limits
Median final pruned pure-genotype callability is 99.85–99.90% across cohorts. PC1/PC2 correlations with final callability are small in magnitude (max |r|=0.151). Some individuals have final pruned missingness >10% because the ten-percent sample screen was applied before LD pruning. This is not proof of a filtering error, but motivates a stricter final-panel sensitivity. The early historical groups broadly overlap the central contemporary cluster. There are peripheral clusters in all four fits, particularly concentrated leading scores in the 2019-only analysis. These could reflect closely related parasites, clone groups, technical effects or other biological differences. Public-release study matches are proxies, not verified source batches. No neutral ancestry, selection, FST, IBD or definitive absence of population structure is established by these outputs alone. Do not use PC covariates for manuscript regression adjustment yet.

Next priorities: compare recorded-GT and DP5; vary LD settings on a fixed cohort/marker panel where appropriate; inspect genotype-level pairwise concordance with overlap and genome-wide relatedness (using parasite-appropriate IBD if support permits); inspect true study provenance, locus accessibility and residual missingness. Retain unfiltered and relatedness-aware plots. No exclusions of historical samples from primary 22-gene variant trajectory analyses are implied.

## Reproducible local commands (Mac)
From the established working directory, with both original archives and the extracted review directory available:

```bash
cd "/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/"
source .venv-pf22/bin/activate
python Stage15_PCA_review/plot_stage15.py Pf22_Stage15_reports.tar.gz --out Stage15_PCA_review/atlas
python Stage15_PCA_review/extended_review.py Pf22_Stage15_reports.tar.gz Pf22_Stage15_SharedSitePCA_v1.zip --out Stage15_PCA_review
```

Tables store sample scores, public release membership proxies, retention, marker distribution, correlations, descriptive one-way group eta-squared (not adjusted effects), score concentration and summary. See validation.txt for checks.
