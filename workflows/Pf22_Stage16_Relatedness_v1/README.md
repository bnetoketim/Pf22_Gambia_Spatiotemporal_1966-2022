# Stage 16 | Relatedness screening and conditional genetic differentiation

## Scientific scope
Based on completed Stage 15 DP5, job 124648: all years 1,892 isolates / 2,048 shared SNPs / 1,316 pruned; 2019 spatial 516 / 3,878 / 3,450; matched 2019–2022 826 / 4,091 / 2,891; contemporary 1,528 / 4,131 / 2,928. Stage 15 has not established global harmonization; contributing-study/batch origin unresolved. The candidate genes and ±10 kb flanks are excluded in those background panels. All three historical strata remain in the full analysis. No change to the 22-gene prevalence analysis.

* Export existing subgroup-specific shared SNP lists and retained isolates from the read-only DP5 PLINK2 background files; exact ID and marker cross-checks against Stage 15; insist on pure 0/2 or NA dosage (not diploid parasite calls). PLINK2 `--export A` uses allele-count columns. Parse allele suffix and convert to ALT-coded haploid 0/1 or missing. Zero does not stand for missing.
* Primary identity-by-state distance: number of discordant pure calls divided by jointly called sites; require ≥80% of panel jointly callable for each pair. Compare the LD-pruned and unpruned shared SNP sets. No mean imputation. Report eligible pairs, nearest neighbours (including tied nearest count), distance histograms and pair screens at ≤0.5%, ≤1%, and ≤2% discordance. These are operational screening thresholds, not validated clone/IBD definitions; results depend on panel ascertainment, MAF, and overlapping calls. Report single-linkage components for ≤1%, which can chain; report maximum observed within-component discordance and a candidate representative (highest panel callability, then lexical ID), but do not delete samples or call components clones. Review nearest neighbours of the ten most extreme isolates on each of PC1 and PC2. A relatedness-aware PCA sensitivity will be planned after inspection of actual components and sample retention.
* Conditional pairwise Hudson FST on shared SNPs before LD pruning, with LD-pruned sensitivity. For group i, n_i pure called isolates, p_i ALT proportion, h_i=2 p_i(1-p_i)n_i/(n_i−1). With n_i≥2 in both groups, between-group difference d=p_i(1−p_j)+p_j(1−p_i); FST=sum[d−(h_i+h_j)/2]/sum[d] over SNPs with d>0. Retain negative estimates. Record numerator, denominator, SNP and chromosome counts, leave-one-chromosome-out range (diagnostic, not confidence interval). Within-group mean h_i per selected SNP includes monomorphic group sites, with actual callable counts. These are conditional marker-panel summaries; not unbiased genome-wide FST or nucleotide diversity per base, and values fitted on different marker panels cannot be directly compared. No region-independent inference from historical year-region strata. Do not claim selection or adjustment for source effects from this analysis.
* Dense shared sites plus verified genomic accessibility and appropriate allele-depth information would be needed for a rigorous genome-wide IBD, per-base pi, Tajima's D or Fws analysis; these are not computed by this pipeline. Stage 14 stripped AD; Fws cannot be reconstructed from GT/DP/GQ alone. IBD requires a separate evaluation of dense haploid informative markers, marker spacing, within-host mixtures, and suitable parasite methods. Do not substitute human pedigree tools/thresholds for malaria relatedness.
* Outputs: 5 plots per population (20 plots in PNG, PDF and SVG), nearest-neighbour/near-pair tables, high-identity components, PCA extremes, distance distributions, conditional FST and diversity matrices/tables on both selected panels, aggregate summary and reproducibility JSON. All plots white backgrounds, navy/sky blue/wine/charcoal.

## Execution: Mac and Topato
Existing Stage 15 job 124649 uses `results_recorded`. This package uses only completed `results_DP5` and writes exclusively to its own folder. It can be submitted independently; do not resubmit Stage 15 or overwrite it.

Mac:
```
cd "/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/"
unzip -o Pf22_Stage16_Relatedness_v1.zip
scp -r -o User='bnetoketim@mrc.gm' Pf22_Stage16_Relatedness_v1 topato.mrc.gm:/mnt/nas2/BEtoketim/plasmodium/
```
Topato:
```
cd /mnt/nas2/BEtoketim/plasmodium/Pf22_Stage16_Relatedness_v1
JOB_ID=$(sbatch --parsable hpc/run_stage16.slurm) && printf '%s\n' "${JOB_ID%%;*}" > stage16_job_id.txt
cat stage16_job_id.txt
```
Monitor:
```
JOB_ID=$(cat stage16_job_id.txt)
sacct -j "$JOB_ID" --format=JobID,State,ExitCode,Elapsed,MaxRSS
tail -n 40 "Pf22_Stage16_${JOB_ID}.log"
cat results_export/STAGE16_EXPORT_STATUS.json
ls -lh results_export/Pf22_Stage16_DP5_genotype_export.tar.gz
```
Check completed exit code and validated export before SCP. No archive overwrite or resubmission into existing output directory. Mac:
```
cd "/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/"
scp -o User='bnetoketim@mrc.gm' topato.mrc.gm:/mnt/nas2/BEtoketim/plasmodium/Pf22_Stage16_Relatedness_v1/results_export/Pf22_Stage16_DP5_genotype_export.tar.gz .
source .venv-pf22/bin/activate
OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 python Pf22_Stage16_Relatedness_v1/local/analyze_stage16.py Pf22_Stage16_DP5_genotype_export.tar.gz --out Stage16_DP5_review
```
Upload `Stage16_DP5_review_share.zip` to the review conversation. The export contains isolate-level genotype data and is intended for local analysis; do not transfer the original BCF or VCF. The local results archive contains deidentified sample IDs and derived outputs, not the raw genotype matrices; handle under existing study data governance. No raw source genotypes are required for the review archive.

## Validation and references
Verified actual Stage 15 archive and input scripts for cohort directories, names, sample and marker counts, variant identifiers, and expected metadata columns. Python and Bash syntax checked. Synthetic 4-cohort input: tested exact mismatch/overlap arithmetic, known identical pair, missing calls, ALT conversion, 20 figures/60 files and results ZIP, and known FST=1 with zero within-group diversity for opposite fixed alleles. PLINK2 HPC execution is not tested locally; the export validates against real data before analysis. No real Stage 16 result generated yet. Local script records actual package versions. Verified Topato PLINK v2.00a6LM AVX2 Intel (2 Mar 2024); Python 3.9.18. See previous Stage 15 software register for BCFtools and HTSlib versions.

PLINK2 documentation: https://www.cog-genomics.org/plink/2.0/data#export and https://www.cog-genomics.org/plink/2.0/formats (raw format).
Hudson FST ratio-of-sums approach: Bhatia et al., Genome Research 2013, doi:10.1101/gr.154831.113. Adapted to one pure call per isolate; not intended as proof of IBD or geographically independent historical structure.
