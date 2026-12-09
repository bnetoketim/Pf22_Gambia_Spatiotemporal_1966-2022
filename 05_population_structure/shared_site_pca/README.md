# Pf22 Stage 15 — shared-site genome-wide PCA (exploratory)

Prepared 21 November 2026. Stage 14 job 124647 completed; the source derivative is 1,624,115 nuclear PASS biallelic SNP records and 1,969 isolates. All 66 GT fingerprints matched, but that is a recovery check, not evidence of harmonization. Do not alter the source or interpret PCA axes as neutral ancestry by default.

## Primary design

* Work from the validated, indexed Stage 14 VCF already on Topato. Preserve every original sample at intake. No raw global callability cutoff: only 218/1,969 have >=90% raw recorded GT callability. The raw genotype missing fraction is 46.0335%; raw calls differ strongly by collection year.
* Primary DP5: mask mixed calls, missing DP and DP<5. These are canonical diploid-coded parasite calls, not diploid parasite genotypes; pure REF and ALT are encoded 0/0 and 1/1 to use PLINK's variance-standardized PCA. Masking rather than assigning the predominant clone avoids false certainty. No HWE filtering, no human KING thresholds. No mandatory GQ because the Stage 14 GQ field is sparsely recorded. Recorded GT (mixed masked) is a separate sensitivity run.
* Exclude the 22 candidate gene intervals plus 10 kb flanks (Stage 14's existing 0-based half-open BED); exclude all sites represented by multiple biallelic records at one position. Candidate-excluded background is not guaranteed neutral or uniformly accessible. No independently verified core/accessibility mask or known source-batch reconciliation; add these before final inference. Retain source variant IDs.
* Cohorts: all 1,969 (three original historical strata, individual years 2014–2022); 582 isolates across five regions in 2019; 877 isolates across six matched 2019/2022 year-region cells (Western, Central River and Upper River); 1,647 contemporary isolates grouped by year. Each panel is fitted separately, so their PCs are not interchangeable. No independent historical-only slope or causal ACT inference is implied.
* For each cohort first identify sites with >=90% pure genotype callability across the cohort and within **every designated subgroup**, and overall cohort MAF >=2%. Then remove samples with >10% missing on the shared panel, re-screen group callability and MAF on retained samples, iterating up to four passes with a monotonically restricted site set. Initial small groups are not dropped silently: an exploratory gate requires each required group to retain >=10 isolates and >=50% of its original size. Pre-pruning shared-site list and retained/excluded isolate IDs are kept. These are provisional operational thresholds, not validated biological thresholds.
* Empirical LD pruning: PLINK2 unphased hardcall r², 100 kb rolling window, step 1, r²=0.2. Sensitivity option r²=0.1 in same window. A panel with <200 pruned sites or <10 represented chromosomes is marked insufficient (operational exploratory gate). Final chromosome distribution and pruned sample completeness are output. A substantial remaining missingness issue is grounds to withhold biological interpretation, not a reason to force a PCA.
* Deterministic PLINK2 PCA, 10 axes, mean-imputed missing entries **only for PCA/GRM after filtering**. Compute variance explained against trace of the corresponding mean-imputed variance-standardized square GRM rather than normalizing by only ten returned eigenvalues. Report correlations of all PCs with raw and final pruned completeness. Before scientific use, inspect source-study proxies, missingness, marker distributions, sample retention, relatedness/IBD and sensitivity across LD parameters and quality rules. Stage 15 is exploratory; not a validated ancestry covariate or evidence of drug selection.
* The local atlas emits white-background navy/sky blue/charcoal/wine-red figures as PNG, SVG and PDF. Year, region, year–region, regional facets, historical strata, PC1–PC2, PC2–PC3, scree, PC/callability diagnostics. No green. Exact scores and variance tables are also saved.

## Verified software

Confirmed on Topato from user runtime output: BCFtools 1.19 linked HTSlib 1.19; standalone BGZIP and Tabix 1.19.1; PLINK v2.00a6LM AVX2 Intel (2 Mar 2024); Python 3.9.18. Also available, not used in this workflow: plink/1.9, vcftools/0.1.16, gcta/1.94.1. Runtime versions are collected per job. BCFtools and PLINK2 are not installed in the packaging environment; the real data run has **not** been executed here. Python syntax, Bash syntax, roster/metadata alignment and cohort sizes checked locally. The job runs synthetic mask and PLINK compatibility checks on installed binaries before the large conversion; if a check fails, it stops with logs and does not touch original data.

## Run on Topato

The package directory must be `/mnt/nas2/BEtoketim/plasmodium/Pf22_Stage15_SharedSitePCA_v1`.

```
cd /mnt/nas2/BEtoketim/plasmodium/Pf22_Stage15_SharedSitePCA_v1
JOB_ID=$(sbatch --parsable hpc/run_stage15.slurm)
printf '%s\n' "${JOB_ID%%;*}" > stage15_job_id.txt
cat stage15_job_id.txt
```

```
cd /mnt/nas2/BEtoketim/plasmodium/Pf22_Stage15_SharedSitePCA_v1
JOB_ID=$(cat stage15_job_id.txt)
sacct -j "$JOB_ID" --format=JobID,State,ExitCode,Elapsed,MaxRSS
tail -n 60 "Pf22_Stage15_${JOB_ID}.log"
cat results_DP5/STAGE15_STATUS.json
```

When completed, transfer `results_DP5/Pf22_Stage15_reports.tar.gz`; do not transfer the VCF, BCF, PGEN or GRM. `COMPLETED_EXPLORATORY` means >=1 primary PCA computed; inspect every individual cohort status. `COMPLETED_NO_ELIGIBLE_PCA` is a scientifically valid outcome if there is inadequate shared support. `FAILED_OR_INCOMPLETE` indicates a technical issue. A compact archive is attempted even after a Python-level failure. No resubmission into an existing result directory, to prevent accidental overwrite; retain all failed logs and discuss next steps before rerunning.

Optional sensitivity after first results reviewed: `sbatch hpc/run_stage15.slurm --mode recorded --ld-sensitivity` (separate `results_recorded`; runs both LD thresholds). Do not run it blindly if DP5 succeeds or fails; decide after reviewing shared support. No mandatory sample deletion from the underlying 22-gene prevalence analysis.

## Mac-side figure atlas

From the established project working directory, with the existing virtual environment:

```
cd "/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/"
source .venv-pf22/bin/activate
python Pf22_Stage15_SharedSitePCA_v1/local/plot_stage15.py Pf22_Stage15_reports.tar.gz --out Stage15_PCA_atlas_DP5
```

The Stage 14 callability audit in `reference_outputs` uses the actual uploaded report and Stage 1 metadata. The original study panel, not this background PCA derivative, remains the basis for 22-gene historical prevalence and spatial comparisons.
