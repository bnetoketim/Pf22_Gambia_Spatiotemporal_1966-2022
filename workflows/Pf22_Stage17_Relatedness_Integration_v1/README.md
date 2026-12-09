# Pf22 Stage 17: Relatedness-aware population structure and variant prevalence

## What is completed in this package

Actual completed Stage16 DP5 review (`Stage16_DP5_review_v2_share.zip`) and target VCF (`Pf22_results_v2.zip`) were analysed. No fabricated or synthetic scientific outcomes are included. The representative selection and target-variant sensitivity are complete; refitting population structure on the actual genotype matrix is still pending execution on Mac, using the already downloaded Stage16 genotype export. Synthetic unit tests verify the fitting functions and figure exports, not the real refit outcomes.

### Main decisions
- The complete historical 1966–2022 and 22-gene analysis remains primary. The historical strata are 1966–1971 WCR (55 originally), 1984–1990 NBR (153), 2001–2008 WCR (114). The matched modern analysis is complementary.
- Stage16 shared-unpruned 1% connected components can chain. The 520-isolate all-years component includes some pairs with discordance 0.1401437. Do not collapse graph components to single isolates.
- Use direct IBS edges meeting thresholds in BOTH DP5 LD02 and shared-unpruned panels, at least ceil(0.8 × panel locus count) jointly called in each. The panels are related, not independent confirmation. Exact match = zero mismatches in both; 1% screen uses integer comparison 100 × mismatch <= joint. These are exploratory threshold choices, not biological IBD cutoffs or evidence of duplicate patients, transmission or clonal lineages. All original data remain unchanged.
- Select a deterministic maximal independent subset, greedily preferring greater Stage15 pruned-genotype completeness, then lexical sample ID. Each excluded isolate has a direct qualifying edge to a retained representative. This is neither an optimal maximum independent set nor a random sample. Primary sensitivity within-cell: historical groups as above, contemporary year × region (2019-only uses region). Retain at least one isolate in each occupied cell. Global 1% screen is additional structure sensitivity only; it loses some cells. Never replace historical results with this subset.
- PCA refit on fixed Stage15 LD02 markers, excluding training-monomorphic sites; training-only allele frequencies and standardization, mean imputation solely for PCA. All original Stage15 retained isolates projected on training basis, output labelled. Independently fitted axes cannot be compared numerically without alignment; compare leading PC subspaces on common retained samples. Verify full-panel PCA subspace against actual Stage15 PCs (>0.98 canonical correlations) and each direct representative edge against actual genotype matrix. Stop if these checks fail. See PLINK2 population stratification guidance https://www.cog-genomics.org/plink/2.0/strat (general principle that relatedness and technical effects can dominate PCA; human-specific KING thresholds not imported into haploid Plasmodium).
- Conditional Hudson ratio-of-sums FST uses unpruned shared SNPs, haploid pure calls, no imputation. Compare full and subset using the same sites where both groups each have >=2 calls in BOTH subsets; retain sites with zero contribution in either dataset, report informative counts. No significance tests. Reconcile original full estimator against Stage16 FST. Still conditional on selected SNPs, NOT unbiased genome-wide FST. Source batch unresolved. No Tajima's D or per-base pi without comparable callable invariant denominators, no Fws without verified within-host allele-depth data.

## Already completed outputs
`reference_outputs/representatives`: graph audit, retention by cohort and cell, explicit sample-to-representative assignment for all four scenarios and cohorts, 2 figures (PNG, PDF, SVG). All-year full DP5 n=1892; within-cell exact n=1387; within-cell 1% n=1249; global 1% n=1137 (24 of 26 cells). First three historical within-cell 1% group sizes 24,67,78, compared to full DP5 55,146,102.

`reference_outputs/target_sensitivity`: re-read 8,011 target VCF records; 6,320 gene-ID-supported sites across 22 genes, all 1,969 IDs linked. Reproduced 37,920 Stage5 count checks (6,320 × 2 definitions × 3 genotype states). 1,213,440 stratum-count rows; full study, full Stage15 cohort, exact-match within-cell and 1% within-cell subsets; historical strata plus contemporary annual and pooled era summaries, 2019 five regions and matched 2019–2022 region-year strata. The GT_recorded estimand is ALT-carrier proportion including mixed genotypes among called GT; GT_DP5 pure-ALT proportion excludes mixed calls and DP<5/missing DP. Both estimands explicitly labelled. Missing calls never treated as reference. No genotype imputation for prevalence. Pooled era comparison descriptive, potentially confounded; early vs later WCR within region only. Matched comparison uses original Stage12 fixed region weights 112:484:281 in each year. The comparison screen uses >=80% GT callability in each relevant stratum, >=10 effective called per stratum, >=5 ALT outcomes and >=5 REF outcomes in total; common-screen descriptions conditional on all compared subsets passing. This is an exploratory descriptive gate, not a final inferential inclusion rule. Full-study Stage12 DP5 pure eligibility exactly reproduced on all 6320 sites (110 temporal, 90 spatial); full-study temporal differences reproduced on all sites and five-region range reproduced for all 90 eligible sites. For spatial range, require all five proportions; incomplete ranges are not interpreted. Previously BH-selected 10 temporal and 16 spatial sites tabulated with old q-values only; no new tests or p-value claims. All ten temporal differences attenuated after within-cell screen, nine retain eligibility; original ascertainment and population dependence remain. Figure 03 shows this explicitly. `all22_stratum_counts.tsv.gz` is large and intended for Python/R, not Excel. Underlying tables unchanged from original archives, new counts recalculated in separate outputs.

### Execute only the remaining structure refits on Mac
Download this ZIP to `/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/`. No new HPC job; do not re-extract the parent VCF.

```bash
cd "/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/"
unzip -o Pf22_Stage17_Relatedness_Integration_v1.zip
source .venv-pf22/bin/activate
OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 OMP_NUM_THREADS=2 \
python Pf22_Stage17_Relatedness_Integration_v1/local/refit_structure.py \
  Pf22_Stage16_DP5_genotype_export.tar.gz \
  Stage16_DP5_review_v2_share.zip \
  --out Stage17_DP5_structure_review
```

The output folder must not already exist; partial failures are deliberately preserved. If it fails, share traceback, do not delete prior output. Success creates `Stage17_DP5_structure_review_share.zip` and `STAGE17_STRUCTURE_STATUS.json` within output. Upload the share ZIP. Alternatively upload the existing 2.3 MB `Pf22_Stage16_DP5_genotype_export.tar.gz` here so the real refit can be performed directly.

## Reproduce completed analyses if needed (not required)
The actual intermediate outputs are included. Exact commands, from the same Mac working directory and activated .venv-pf22:

```bash
python Pf22_Stage17_Relatedness_Integration_v1/local/test_synthetic.py
python Pf22_Stage17_Relatedness_Integration_v1/local/select_representatives.py Stage16_DP5_review_v2_share.zip --out Stage17_representatives_reproduction
python Pf22_Stage17_Relatedness_Integration_v1/local/integrate_target_prevalence.py Pf22_results_v2.zip Pf22_Stage5_v2_results.zip Pf22_Stage1_QC_results.zip Stage17_representatives_reproduction/representative_assignments.tsv --out Stage17_target_reproduction
python Pf22_Stage17_Relatedness_Integration_v1/local/check_stage12_signals.py Pf22_Stage12_MatchedGeoTemporal_v1.zip Stage17_target_reproduction
python Pf22_Stage17_Relatedness_Integration_v1/local/render_signal_sensitivity.py Stage17_target_reproduction
```

Stage16 palette preserved: #183B65, #6FA6CF, #87354C, #606B78, #B5BDC6, white; FST difference sky blue–white–wine, symmetric zero-centered. Export figures PDF/SVG/PNG. All inferences remain descriptive/exploratory given unresolved source provenance. No change to the final deck yet; full figure selection after remaining analysis and marker-specific interpretation.
