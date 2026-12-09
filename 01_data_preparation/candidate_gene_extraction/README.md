# Gambian *P. falciparum*: one-pass 23-target VCF extraction

## Inputs
- `list_of_targeted_genes_ORIGINAL.txt`: user-supplied Supplementary Table S1, 23 entries.
- `23_target_intervals.tsv`: precisely parsed 23 gene loci, 22 nuclear + mitochondrial CYTB (`PF3D7_MIT02300`). Coordinates are the user's original entries; no coordinates were adjusted.
- `study_samples_1969.txt`: previously audited 1,969 study sample identifiers.
- `appendix_sites_120_PX1_NFS1.tsv`: previous PX1/NFS1 Appendix allele list (97 PX1 + 23 NFS1), used only for exact CHROM/POS/REF/ALT presence audit.
- `extract_23_targets.py`: Python standard library script, single pass through *complete* parent plain-text VCF.
- `run_Pf23.slurm`: configurable SLURM script, edit paths and enable bcftools/htslib HPC module.

## Quick steps

On Mac (after downloading and unzipping the package into `~/Downloads/Pf23_HPC_Extraction`):

```bash
scp -r "$HOME/Downloads/Pf23_HPC_Extraction" \
  'bnetoketim@mrc.gm@topato.mrc.gm:/mnt/nas2/BEtoketim/plasmodium/'
```

Connect to HPC (explicit -l syntax avoids ambiguity from username containing @):

```bash
ssh -l 'bnetoketim@mrc.gm' topato.mrc.gm
```

Inside HPC:

```bash
cd /mnt/nas2/BEtoketim/plasmodium/Pf23_HPC_Extraction
ls -lh ../pass_core_PF_GM_ALL_PAMGEN_OTHERS_WGS_updated.vcf
command -v python3
command -v bcftools || { command -v bgzip; command -v tabix; }
python3 extract_23_targets.py \
  --vcf ../pass_core_PF_GM_ALL_PAMGEN_OTHERS_WGS_updated.vcf \
  --targets 23_target_intervals.tsv \
  --samples study_samples_1969.txt \
  --appendix appendix_sites_120_PX1_NFS1.tsv \
  --outdir results --mode preflight
sbatch run_Pf23.slurm
```

If your HPC has no SLURM, execute `bash run_Pf23.slurm` **only inside a permitted HPC compute allocation**, not on the login node. If it uses a different scheduler, translate resource requests accordingly. The SLURM script's `#SBATCH` lines request 2 CPUs, 8G RAM and 24 h; adjust cluster policy as necessary.

Output: `results/Pf23_TARGETS_1969.vcf.gz` (BGZF + `.tbi`), `Pf23_EXTRACTION_REPORT.txt`, `Pf23_gene_coverage.tsv`, `Pf23_variant_catalog_study_QC.tsv`, `Pf23_source_contig_audit.tsv`, `Pf23_appendix_allele_presence.tsv`.

Download results from Mac:

```bash
mkdir -p "$HOME/Downloads/plasmodium/Pf23_results"
scp -r 'bnetoketim@mrc.gm@topato.mrc.gm:/mnt/nas2/BEtoketim/plasmodium/Pf23_HPC_Extraction/results/.' \
  "$HOME/Downloads/plasmodium/Pf23_results/"
```

## Method and limitations

- The source plain-text VCF is streamed read-only; no 120GB copy, no whole-genome indexing, no full-file memory load. The retained 1,969 VCF genotype columns are ordered exactly as the sample roster.
- All source VCF records whose recorded span intersects any requested interval are retained, regardless of `SNPEFF_EFFECT`, FILTER, allele frequency or missense status. The output contains each original variant record once, even for overlapping gene intervals. Matching intervals are listed in the QC catalogue.
- Numeric nuclear CHROM `1` to `14` (and `chr7`, etc.) are normalised to `Pf3D7_01_v3` ... `Pf3D7_14_v3`. Existing canonical names are retained.
- **Mitochondrial caution**: The target list specifies `Pf3D7_MIT_v3:3492..4622`. The parent VCF header declares `Pf_M76611`; MalariaGEN also uses this mitochondrial contig. The pipeline provisionally matches these names at the supplied coordinates and emits `Pf_M76611`. Confirm matched CYTB gene annotations and reference allele concordance with the exact HPC FASTA before biological analysis. It does NOT perform sequence alignment/liftover.
- `INFO/AC`, `AN`, `AF`, `DP`, `MLEAC`, `MLEAF` originate from the full cohort and are stripped from the study-only output to avoid using stale full-source estimates. Per-site genotype call rates / non-reference carrier counts appear in the QC table. Genotype `GT` fields are not recoded; mixed/diploid-coded calls require a malaria-specific downstream policy.
- No record at a site does **not** establish a reference genotype or a zero frequency. Invariant sites and gVCF reference blocks are not reconstructed.
- Because this source itself is already called and filtered, the VCF cannot recover variants absent from the parent file (e.g., a missing E1023G variant), even if the reference genome includes those positions.
- Copy output/report to Mac, review coverage of all 23 genes and CYTB, audit 120 previous alleles, then compare per-sample genotype concordance with Martha and Fadel before declaring this callset final for the manuscript.
- The source is checked for sorted chromosome order and complete record lines during extraction; the sample roster must match exactly. Reference-matched alleles are not validated unless you separately run `bcftools norm` against the actual reference FASTA used for variant calling.

### Optional extra validation when HPC FASTA is available

Use the exact FASTA from the header, not a different genome version:

```bash
# ONLY after locating the exact reference FASTA:
# bcftools norm --check-ref e --fasta-ref /path/to/Pfalciparum.genome.fasta \
#   --output-type z --output results/Pf23_REF_CHECKED.vcf.gz results/Pf23_TARGETS_1969.vcf.gz
```

Do not replace the original extracted VCF with a reference-corrected version until differences, particularly mitochondrial coordinates, are investigated.
