# PX1/NFS1 laptop VCF region completeness and extraction — v3

**Important:** This package does not itself contain or access the large parent VCF. It must be run on the Mac on which that file exists. The original input file is only opened for reading and is never edited. The scripts have been tested on a small synthetic parent VCF and the previously uploaded PX1 biallelic VCF, **not** on the user's unshared 75.87 GiB download.

## Target coordinates (Pf3D7 reference)

|Gene|ID|Chromosome|1-based inclusive interval|
|---|---|---|---|
|PX1|PF3D7_0720700|Pf3D7_07_v3|889883–899213|
|NFS1|PF3D7_0727200|Pf3D7_07_v3|1156175–1158838|

## Step 1: Installation

Unzip this package into `~/Downloads/plasmodium/PX1_NFS1_Local_Recovery_v3` and run it from Terminal. Required software: Rscript and Python 3. **No Python packages or R libraries are needed**. The Python engine uses random byte seeks for the uncompressed VCF; it never imports the parent into memory.

## Step 2: Check whether the partial download extends past both target regions

```bash
cd "$HOME/Downloads/plasmodium/PX1_NFS1_Local_Recovery_v3"
Rscript run_local_PX1_NFS1.R probe
```

Alternatively, use Python directly:

```bash
python3 local_pnx_probe_extract.py probe "$HOME/Downloads/plasmodium/pass_core_PF_GM_ALL_PAMGEN_OTHERS_WGS_updated.vcf"
```

The program creates a new timestamped directory in `~/Downloads/plasmodium/` with `LOCAL_PX1_NFS1_STATUS.txt` and `SPARSE_POSITION_CHECK.tsv`. The key fields are:

- `Last COMPLETE variant`: the final fully transferred record detected near the end of the incomplete file;
- `Sparse chromosome/position ordering nondecreasing`: whether the sampled offsets support sorted chromosome and position order;
- `PX1 ... completeness` and `NFS1 ... completeness`: true only if the transferred portion continues past each gene interval;
- `BOTH targets complete in transferred prefix`: true only when both requirements hold.

For example, a final complete record on chromosome 9 implies the chromosome 7 intervals are earlier in the transferred prefix, **provided the VCF is chromosome-and-position sorted**. A final record on chromosome 5 means chromosome 7 is not yet in the transferred prefix.

Important: "interval complete" only means the relevant byte ranges should already be present, not that every genome base has a callable genotype, and not that a missing variant necessarily has reference genotype.

## Step 3: Extract the study-specific chromosome 7 VCF (only if BOTH are complete)

```bash
cd "$HOME/Downloads/plasmodium/PX1_NFS1_Local_Recovery_v3"
Rscript run_local_PX1_NFS1.R extract
```

New timestamped output folder contains:

- `PX1_NFS1_study_samples.vcf.gz`: ordinary gzip-compressed VCF containing both regions, with the 1,969 matched study sample columns (if they all match). `CHROM` normalized to `Pf3D7_07_v3` in this output only.
- `variant_catalog_study_QC.tsv`: all recovered records and study-sample missingness, ALT-carrier and mixed-genotype counts;
- `appendix_allele_recovery.tsv`: 120 expected Appendix alleles and presence/absence status, including 15 retained variants;
- `LOCAL_PX1_NFS1_STATUS.txt`: comprehensive summary, source CHROM, final fully downloaded variant, annotation breakdown and caveats.
- `SPARSE_POSITION_CHECK.tsv`: independent byte-position order checks.

This is a region-record extraction, including synonymous, nonsynonymous, intronic and any other records present at the coordinates. It is **not** restricted to NON_SYNONYMOUS_CODING.

The compressed VCF is **ordinary gzip, not BGZF**; when ready for bcftools/tabix indexing, use `bgzip -c PX1_NFS1_study_samples.vcf > PX1_NFS1_study_samples.vcf.gz` on a decompressed intermediate or re-compress the extracted gzip stream using `gzip -dc ... | bgzip -c > ...`. The source VCF's INFO values `AC`, `AF`, `AN`, `MLEAC`, `MLEAF`, `DP` still refer to its original 4,469-sample callset and must not be treated as 1,969-sample statistics.

## Further safeguards

- The engine refuses an unexpectedly unsorted source for sparse extraction. Sparse chromosome checks are not a formal whole-file sort audit.
- It refuses to call the two regions complete if the last complete variant has not passed the NFS1 endpoint. An explicitly labelled `--allow-partial` option exists for exploratory work only.
- The engine uses 20 kb upstream lookback to include ordinary deletions crossing interval boundaries; exceptionally long structural variants starting further upstream would require a separate scan.
- It preserves the original genotype encoding. Mixed `0/1` and `1/1` genotypes require malaria-specific interpretation before statistical modelling.
- Exact match to previous Appendix alleles is assessed by chromosome, position, REF and ALT. A site absent from the VCF is **not** coded as a zero-frequency allele.
- It does not establish genotype concordance with Martha's or Fadel's files; that comparison comes after extraction.
- The original incomplete parent VCF can be removed from your laptop once the small extracted outputs are backed up and validated, *provided the full intact source is secure on HPC*.

## HPC plan if this downloaded prefix is insufficient

If the prefix does not cover both intervals, do **not** run another huge download. On HPC, create one authoritative list of the **22 target gene IDs and their reference-build-matched genomic intervals**, perform a single coordinate-sorted scan of the complete parent VCF, subset to the same 1,969 study IDs and produce one combined 22-gene BGZF VCF with an index. This avoids merging together callsets derived from separate sources. Keep original extracted records for harmonization and genotype concordance audit before replacing prior analysis inputs.
