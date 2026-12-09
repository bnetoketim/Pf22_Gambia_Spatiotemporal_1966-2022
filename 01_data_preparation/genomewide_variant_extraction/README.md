# Stage 14 — genome-wide source recovery and genotype-readiness audit

**Project:** Gambian *Plasmodium falciparum*, 22 nuclear genes, 1966–2022, 1,969 study samples.

**Permanent Mac project directory:**
`/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/`

**Original full-source VCF on Gambian HPC (previously reported):**
`/mnt/nas2/BEtoketim/plasmodium/pass_core_PF_GM_ALL_PAMGEN_OTHERS_WGS_updated.vcf`

**What this package does:**
1. Reconciles the 1,969 study roster with the Stage 13 Pf7/Pf8 metadata-ID crosswalk.
2. Creates interval masks for all 22 genes with 0-, 5-, 10- and 20-kb padding (for later *sensitivity analyses*, not blanket variant exclusion).
3. Generates and tests **66 study-genotype fingerprints** (three per gene) from the existing targeted VCF. The input and each fingerprint span all 1,969 study isolates.
4. Checks the **full-parent VCF on HPC** without assuming a partial laptop copy is complete. HPC preflight checks sample roster, source size, declared contigs, first records and physical last-record line shape.
5. If preflight passes and you submit the HPC job, streams the full parent VCF **once**, retains the original study sample order, 14 nuclear chromosomes and upstream `PASS` biallelic A/C/G/T SNP records, outputs a separate BGZF-indexed VCF with `GT:DP:GQ`, and measures per-sample genotype completeness and mixed-call fractions.
6. Compares the source-derived genotypes with **all 66 fingerprint sites across all 22 genes**. Refuses to label the extract validated if sentinels or chromosome/site-count gates fail.
7. After transferring small reports back, joins genome-wide observed GT completeness/mixed calls to year and region (not an inferred ancestry or clonality classification).

**Not performed here:** empirical LD pruning, whole-genome PCA, IBD, F_WS, population-structure correction, harmonized multi-release variant re-calling or model-based ancestral inference. These require an appropriate verified, source-comparable genome-wide variant dataset and additional analytical decisions.

## A. Mac: prepare and validate all 22 genes

Download the Stage 14 ZIP to `~/Downloads/`, then:

```bash
cd "/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/"
unzip -q "$HOME/Downloads/Pf22_Stage14_GenomewideRecovery_v1.zip"
source .venv-pf22/bin/activate
bash Pf22_Stage14_GenomewideRecovery_v1/run_stage14_mac.sh
```

This reads the *already generated* targeted VCF (if present) and writes:

- `results_mac/STAGE14_MAC_READINESS.json`
- `results_mac/01_public_release_match_by_year.tsv`
- `inputs/Pf22_22gene_GT_sentinels.tsv`
- four interval mask files in 0-based BED format (each has a `noheader.bed` version).

The ZIP also contains **ready-to-use, previously validated** sentinels, roster and metadata crosswalk. The Mac step regenerates the sentinel/mask files to check consistency against your own local input. This does not read or copy the 120-GB parent VCF.

## B. Transfer the small Stage 14 code package to HPC

From a **Mac Terminal**:

```bash
cd "/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/"
scp -o User='bnetoketim@mrc.gm' -r Pf22_Stage14_GenomewideRecovery_v1 \
  topato.mrc.gm:/mnt/nas2/BEtoketim/plasmodium/
ssh -l 'bnetoketim@mrc.gm' topato.mrc.gm
```

On the **HPC login node**, first run **only the lightweight preflight**:

```bash
cd /mnt/nas2/BEtoketim/plasmodium/Pf22_Stage14_GenomewideRecovery_v1
python3 hpc/01_preflight_parent.py \
  --source /mnt/nas2/BEtoketim/plasmodium/pass_core_PF_GM_ALL_PAMGEN_OTHERS_WGS_updated.vcf \
  --roster inputs/study_samples_1969.txt \
  --outdir results_hpc \
  --minimum-source-bytes 100000000000
cat results_hpc/01_HPC_SOURCE_PREFLIGHT.json
```

**Do not continue unless `"can_advance": true`.** This minimum-size guard applies to the *previously documented ~120 GB plain-text parent*, not to arbitrary compressed VCFs. It is intended to reject the known incomplete ~75.9-GiB laptop copy. A complete-looking last line cannot prove that all upstream chromosomes and samples were originally generated; that requires the full stream audit and upstream callset documentation.

## C. HPC compute node: stream the whole-genome parent

Ensure `bgzip` and `tabix` are available from your HPC environment; if necessary, load an appropriate site module for htslib. Also confirm `sbatch` is available and the requested job resources match local HPC policy.

```bash
command -v bgzip
command -v tabix
command -v sbatch
cd /mnt/nas2/BEtoketim/plasmodium/Pf22_Stage14_GenomewideRecovery_v1
sbatch hpc/run_stage14_hpc.slurm
```

The job **reads the source VCF without changing it** and places the output under `results_hpc/`. It requires 14 chromosomes, at least 50,000 retained SNPs overall, at least 1,000 SNPs on each chromosome, all 66 sentinel SNPs with matching 1,969-isolate genotype fingerprints, and successful BGZF/tabix completion. These thresholds are source-integrity *screening gates*, **not final PCA filters**.

`STAGE14_HPC_EXTRACTION_STATUS.json` must say `COMPLETED_VALIDATED`. If validation fails, a `.partial` VCF remains and must **not** be used for PCA. The `.partial` file is deliberately protected from silent overwriting. Investigate any failure before rerunning or deleting it.

The full-genome output may be large. **Keep it on HPC** until we have inspected QC and designed the Stage 15 PCA/IBD subsets. Do not download or upload the full genome-wide VCF at this stage.

## D. Copy back only the small reports

On the HPC after the extraction has finished:

```bash
cd /mnt/nas2/BEtoketim/plasmodium/Pf22_Stage14_GenomewideRecovery_v1
tar -czf Pf22_Stage14_HPC_reports.tar.gz \
  results_hpc/*.json results_hpc/*.tsv
```

On Mac:

```bash
cd "/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/"
scp -o User='bnetoketim@mrc.gm' \
  topato.mrc.gm:/mnt/nas2/BEtoketim/plasmodium/Pf22_Stage14_GenomewideRecovery_v1/Pf22_Stage14_HPC_reports.tar.gz \
  Pf22_Stage14_GenomewideRecovery_v1/
cd Pf22_Stage14_GenomewideRecovery_v1
tar -xzf Pf22_Stage14_HPC_reports.tar.gz
cd ..
python3 Pf22_Stage14_GenomewideRecovery_v1/local/03_postflight.py \
  --package Pf22_Stage14_GenomewideRecovery_v1
zip -qr Pf22_Stage14_reports_for_review.zip \
  Pf22_Stage14_GenomewideRecovery_v1/results_hpc \
  Pf22_Stage14_GenomewideRecovery_v1/results_mac_postflight \
  Pf22_Stage14_GenomewideRecovery_v1/results_mac
```

Upload only `Pf22_Stage14_reports_for_review.zip` for review, along with the `sbatch` job log if something failed. The large source-derived VCF stays securely on HPC.

## Scientific caveats

- A source-derived, PASS-filtered genome-wide SNP VCF is **not** a multi-source batch-harmonized callset. Metadata-ID overlap with Pf7/Pf8 does not establish which upstream release actually supplied genotypes.
- The retained SNPs are **ascertained sites**; their completeness and allelic diversity do not establish whole-genome callable proportions or invariant-site diversity.
- Mixed GT values remain identifiable as `0/1`; they are not automatically converted into diploid human-style heterozygosity or used as PCA dosages. Missing GT remains missing. Haploid and mixed infections require separate analysis policies at Stage 15.
- `DP`/`GQ` are retained *when the source provided them*. Missing depth cannot be assumed to be adequate; nonuniform depth availability requires explicit scenario sensitivity.
- A mask excluding the 22 targets plus flanks can help define a background SNP set, but it does **not** prove neutrality across the remaining genome; hypervariable, subtelomeric and selective-sweep regions require additional masks or sensitivity analyses.
- The full-parent source was **not uploaded here**. The actual ~120-GB HPC extraction and BGZF/tabix production path are therefore **not empirically executed** in this package. The Python parsing and genotype-concordance checks were tested on the existing 1,969-isolate target VCF and on a labeled synthetic 14-chromosome test file.
- Final *eBioMedicine* structure figures will require validated genome-wide data. Diagnostic 22-gene PCA figures from Stage 13 remain technical QC figures, not ancestry figures.
