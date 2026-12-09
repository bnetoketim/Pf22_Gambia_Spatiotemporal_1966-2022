# Stage 18 — Antimalarial treatment-era comparisons and resistance-marker interpretation

Study: Gambian Plasmodium falciparum, 1966–2022, 1,969 isolates, 22 nuclear candidate genes. This package contains **actual computed Stage 18A outputs** and a separate **Stage 18B HPC marker-record audit**. The source has not been uniformly recalled or globally harmonized; source batch is unresolved. No original input is changed. The marker audit is not yet executed on Topato.

## Stage 18A: completed, descriptive

The original Lancet classification (historical ≤2008 vs established ACT era ≥2014) is retained as a legacy comparison, not a claim that all 2008 isolates were untreated with ACT. Primary treatment-policy interpretation uses 1966–2001 vs 2014–2022, separating the 78 Western isolates sampled in 2008. No data during 2009–2013. Historic sampling strata remain 1966–1971 Western (55), 1984–1990 North Bank (153), and 2001–2008 Western (114). CQ+SP replaced CQ monotherapy in late 2004; policy decision for AL in 2005; national rollout in 2008. Individual treatment and access are unknown. National policy is not patient-level exposure. No continuous trend across the gap and no selection coefficients or causal interaction model.

Six contrasts: original era (322 vs 1647); strict earlier era (244 vs 1647); Western legacy (169 vs 643); Western strict (91 vs 643); 2008 Western vs established ACT-era Western (78 vs 643); strict Western earlier vs 2008 (91 vs 78). Full cohort primary. Sensitivities: Stage17 full DP5 PCA-panel subset, within-cell exact dual-panel screen, within-cell ≤1% dual-panel screen. Do not interpret high similarity as IBD or collapse into connected-component clones. All comparisons use exactly the same SNP catalog (6,320 gene-ID-supported biallelic records from 8,011 targeted records, across all 22 genes). Counts independently reproduce 37,920 genotype-state totals from Stage5. No LD pruning of target variants.

Two depth definitions (recorded GT and DP≥5) crossed with two outcome definitions (pure ALT/(pure REF+pure ALT); inclusive ALT carriers/(REF+ALT+mixed)). Missing/excluded calls never count as REF. Primary DP5 pure estimates; inclusive estimates are observed isolate-carrier fractions, not haploid allele frequencies. Each contrast retains all sites. Adequately supported: ≥80% actual outcome denominator / sampled in BOTH groups, at least 10 effective calls per group. Eligible polymorphic screen further requires ≥5 total ALT outcomes and ≥5 total non-ALT outcomes over the two groups. 90% alternate callability screen included. One-era-only detection is NOT biological emergence or absence. More samples in the later era increase detection probability. Wilson intervals are nominal descriptive intervals, not relatedness-adjusted. No new p-values or causal inference. Western restriction mitigates geography differences only; cannot remove source, finer geographic, or time confounding. Gene medians are descriptive, equally weighted across contrast-specific eligible sites; comparisons across genes/panels do not use the same markers and cannot represent gene-wide selection. Grey indicates no eligible site, not zero. Historical-stratum trajectory plots use a categorical axis; Western yearly plots use exact collection year. Selection of one illustrative missense variant per gene uses largest absolute observed contrast, not evidence of replication or phenotype. Unsupported genes stay visible.

### Important output files
- `results/STATUS.json`, `EXECUTION_LOG.txt`, `contrast_summary.tsv`, `gene_summary.tsv`, `sensitivity_common_support.tsv`.
- `results/site_catalogue_6320.tsv` joins by site_id to `all22_group_counts.tsv.gz` (all primary and full-study year-level groups; all subsets for pooled contrasts) and `all22_era_contrasts.tsv.gz` (6 contrasts × 2 depths × 2 outcomes × 4 subsets × 6,320 sites). TSV gzip files can be read directly in R or Python; no need to unpack.
- `results/primary_eligible_sites.tsv`, `selected_trajectory_sites.tsv`, `selected_historical_trajectory_sites.tsv`, `K13_WHO_marker_representation.tsv`, `K13_era_all_sites.tsv`, `K13_historical_trajectory_counts.tsv`, `gene_interpretation_register.tsv`.
- 9 figure layouts, each PNG (300 dpi), PDF and SVG; exact Stage16 navy #183B65, sky blue #6FA6CF, wine #87354C, grey #606B78, light grey #B5BDC6. Heatmap: sky blue through white (zero) to wine, symmetric scale.

### Reproduce Stage 18A if desired (Mac; already completed)
```bash
cd "/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/"
source .venv-pf22/bin/activate
OUT="Stage18_era_repeat_$(date +%Y%m%d_%H%M%S)"
OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 OMP_NUM_THREADS=2 python Pf22_Stage18_TreatmentEra_v1/local/analyze_era.py --project "$PWD" --out "$OUT"
python Pf22_Stage18_TreatmentEra_v1/local/render_historical_atlas.py "$OUT"
```
Input files expected in project root: Pf22_results_v2.zip, Pf22_Stage5_v2_results.zip, Pf22_Stage1_QC_results.zip. Representative selection bundled from Stage17. The repeat creates a separate unique output directory. Original execution and tests are bundled, not dependent on re-running.

## Stage 18B: pending, indexed source-marker check on Topato

The 87 annotated K13 records span amino acid positions 9–348, and the entire target variant catalogue contains no records overlapping the codons of any of the 14 WHO 2026 validated markers (NCBI gene ID 814205, 3D7 single-exon CDS NC_004331.3:1724817–1726997, complement). Of the 6 WHO candidate markers only E252Q has an exact represented target record; zero pure ALT among 319 historical / 1493 established ACT-era effective DP5 calls, not proof of absence. K189T common but not a 2026 WHO validated/candidate marker. A578S not associated with artemisinin resistance in WHO summary. Coronin only lab-supported potential markers; PM2/3 resistance evidence is copy-number/haplotype dependent, cannot deduce from these SNPs. Other candidate gene variants are not automatically resistance markers. Interpretation is bounded by the 2026 official summary; full WHO potential-marker workbook was not retrievable here; do not interpret as an exhaustive negative evidence screen. See references.tsv.

The indexed Stage14 VCF is used directly. Extract complete K13 CDS interval, plus **11 exact conventional SNP alleles** in pfcrt, pfmdr1, pfdhfr and pfdhps; E252Q and K189T have exact keys as well. Exact genomic REF/ALT from GenRe-Mekong Table 2 and target catalogue; no inferred genotype at a missing record. Alternative alleles at queried positions are listed. If record present, sample-level GT/DP and exact allele counts for era, region and group sensitivity. K13 codon overlap reports are NOT amino-acid calls; any new overlapping record must be checked against a verified 3D7 coding reference sequence and exact REF/ALT before assigning WHO mutation status. A marker absent from this PASS biallelic SNP VCF may be absent from panel, filtered, multiallelic or not called; never infer a negative result from record absence. No claims about PfCRT CVIET haplotypes, PfMDR1/PM2/3 amplification or full parasite resistance phenotype. The old standalone 2020 Sanger cohort is not merged with the WGS cohort.

HPC-only code is validated with Python syntax, bash syntax, and a fixture taken from the two existing actual K13 target records. Ten independent group-count checks agree with Stage18; absent comparator alleles do not acquire fabricated zero counts. Topato bcftools execution is not yet tested. Module versions are inherited from previously verified Stage14/15. No scanning the 125.6 GB parent VCF and no copying the 2.1 GB Stage14 VCF.

### Mac: download and unzip the full package in project directory, then transfer code & inputs only
```bash
cd "/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/"
unzip -o Pf22_Stage18_TreatmentEra_v1.zip
ssh -l 'bnetoketim@mrc.gm' topato.mrc.gm 'mkdir -p /mnt/nas2/BEtoketim/plasmodium/Pf22_Stage18_TreatmentEra_v1'
scp -r -o User='bnetoketim@mrc.gm' Pf22_Stage18_TreatmentEra_v1/hpc Pf22_Stage18_TreatmentEra_v1/inputs topato.mrc.gm:/mnt/nas2/BEtoketim/plasmodium/Pf22_Stage18_TreatmentEra_v1/
```
### Topato: submit
```bash
cd /mnt/nas2/BEtoketim/plasmodium/Pf22_Stage18_TreatmentEra_v1
JOB_ID=$(sbatch --parsable hpc/run_stage18_markers.slurm) && printf '%s\n' "${JOB_ID%%;*}" > stage18_job_id.txt
cat stage18_job_id.txt
```
### Topato: check
```bash
cd /mnt/nas2/BEtoketim/plasmodium/Pf22_Stage18_TreatmentEra_v1
JOB_ID=$(cat stage18_job_id.txt)
sacct -j "$JOB_ID" --format=JobID,State,ExitCode,Elapsed,MaxRSS
tail -n 40 "Pf22_Stage18_${JOB_ID}.log"
cat "results_markers_${JOB_ID}/STAGE18_MARKER_STATUS.json"
ls -lh "Pf22_Stage18_marker_reports_${JOB_ID}.tar.gz"
```
Expected `COMPLETED_MARKER_RECORD_AUDIT` with saved exact and codon representation reports. Zero represented markers is a legitimate result, not computational failure. Each run preserves job-specific results and archive; stable symlink created only after success. On success download archive using the stable name (confirm it points to latest completed job).
```bash
cd "/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/"
scp -o User='bnetoketim@mrc.gm' topato.mrc.gm:/mnt/nas2/BEtoketim/plasmodium/Pf22_Stage18_TreatmentEra_v1/Pf22_Stage18_marker_reports_latest.tar.gz Pf22_Stage18_marker_reports.tar.gz
```
Upload `Pf22_Stage18_marker_reports.tar.gz` for final exact mutation interpretation, validation, and figures. Only after that will Stage18B be complete.
