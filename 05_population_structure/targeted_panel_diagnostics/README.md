# Pf22 Stage 13 — Population-structure readiness, source-metadata crosswalk and targeted-panel PCA diagnostics

## Scientific scope

This stage is a **data/provenance readiness analysis**, not a completed genome-wide PCA/IBD/LD/selection analysis. All **22 study genes** and **6,320 gene-annotated variant sites** are retained in the QC register. The original VCF has 8,011 interval-overlapping records; the 1,691 records without the required gene-ID support are not silently treated as part of the 6,320 study variant register.

The study uses **1,969 isolates** and includes samples collected **1966–2022**. The sample-level PCA diagnostics here use **2019 and/or 2022 only**, while the 1,969-sample public-release crosswalk uses the complete roster. These restricted diagnostics are not substitutes for the full historical study.

### Why this stage is needed

Stage 11 showed a major historical/recent difference in variant-site GT callability, and Stage 12's 2019/2022 comparisons remain exploratory. Targeted antimalarial candidate genes are *not* a genome-wide neutral SNP panel. PCA here is solely a technical diagnostic: locus selection, mixed infections, missing calls and region-year sampling can all distort the PCs. **Never use these targeted-panel PCs as validated ancestry covariates, assert migration/admixture from them, or infer resistance from PCA groups.** Mixed GTs remain explicitly mixed for QC; they are coded as missing in the pure-GT PCA and are mean-imputed *only within that diagnostic calculation*. Site-level DP ≥5 is provisional.

### Inputs required

Place the following files under your working directory (these were supplied in earlier stages):

```
/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/
  Pf22_results_v2/Pf22_TARGETS_1969.vcf.gz
  Pf22_Stage1_QC_Metadata_v1/results/metadata_linked_1969.tsv
  Pf22_Stage13_StructureReadiness_v1/
    run_stage13.py
    run_stage13.sh
    inputs/site_index_stage12.tsv
```

The 6,320-row site index was derived from the Stage 12 gene-annotated register, with per-site, recorded Stage 12 DP5 eligibility flags. The script checks exact sample ID matches; it does not modify the existing metadata, VCF or Stage 12 outputs.

### Recommended run on your Mac

```bash
cd "/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/"
unzip -q "$HOME/Downloads/Pf22_Stage13_StructureReadiness_v1.zip"
source .venv-pf22/bin/activate
bash Pf22_Stage13_StructureReadiness_v1/run_stage13.sh
```

The script downloads **only public sample metadata** (not WGS/large genotype files) from MalariaGEN Pf7 and Pf8 when the URLs are reachable. It continues without those files if downloads fail; **unavailable metadata is reported as NOT CHECKED, never as a negative match**. To skip downloads explicitly:

```bash
FETCH_PF_METADATA=0 bash Pf22_Stage13_StructureReadiness_v1/run_stage13.sh
```

The script zips your results into `Pf22_Stage13_results.zip` in the working directory. Upload it for review. The bundled `reference_outputs/` has results independently calculated from the uploaded VCF **without** the external public metadata tables (which were not accessible for bulk download in this environment).

To check extra local genomic files **without scanning their full variant records**, pass one or more optional candidate VCF paths directly:

```bash
python3 Pf22_Stage13_StructureReadiness_v1/run_stage13.py \
  --root "/Users/blessednseetoketim/Documents/non_conventional_manuscript/plasmodium/" \
  --candidate-vcf "/path/to/COMPLETE_genomewide_calls.vcf.gz"
```

A VCF *header/sample-ID overlap does not establish genome-wide marker coverage, file completeness, release provenance or compatibility.* A partial 75 GiB download must not be assumed complete. BCF inspection requires `bcftools`; only the header/sample roster is read.

### Public metadata links

- **Pf7**: https://zenodo.org/records/18711720/files/Pf7_samples.txt?download=1
- **Pf8**: https://pf8-release.cog.sanger.ac.uk/metadata/Pf8_samples.txt
- **Pf7 release and provenance documentation**: https://www.malariagen.net/data_package/open-dataset-plasmodium-falciparum-v70/
- **Pf8 release and provenance documentation**: https://www.malariagen.net/data_package/open-dataset-plasmodium-falciparum-v80/

Public metadata fields can identify study, collection year, sequencing sample type, genome-wide callability and QC status *where explicitly present*. An exact public sample ID match confirms a listed sample, **not** that a particular genotype in the merged VCF came from that exact release. Year and region mismatches require manual adjudication. Public metadata are also not a substitute for per-sample variant-calling batch mapping.

### Main outputs

| Output | Purpose |
| --- | --- |
| `01_sample_22gene_DP5_QC_2019_2022.tsv` | Sample-level genotyping-completeness diagnostics for all 6,320 gene-supported sites |
| `02_year_region_22gene_panel_DP5_QC.tsv` | 2019/2022 region-by-year sample callability |
| `03_all22_gene_year_region_DP5_QC.tsv` | All 22 genes × 8 sampled region/year groups: pure REF, pure ALT, mixed, missing |
| `04_*_site_eligibility.tsv` | Explicit eligibility and exclusion reasons for targeted-panel PCA |
| `05_*_sample_PCs.tsv` | **Technical diagnostic PCs, NOT ancestry PCs** |
| `06_*_sample_PCs.tsv` | Physical 5 kb-distance thinning sensitivity (not LD pruning) |
| `07_panel_PCA_diagnostic_summary.tsv` | Site/sample counts and |correlation| of PC1 with callability |
| `08_Pf7_Pf8_public_metadata_sample_crosswalk.tsv` | Per-sample release matching when public sources available |
| `09_Pf7_Pf8_match_counts_by_year_region.tsv` | By-year/region match totals |
| `10_optional_genomewide_source_header_inventory.tsv` | Optional source VCF header/sample-ID overlap only |
| `figure_01_*` | Sample callability by year/region |
| `figure_03_*` | PC1–genotype completeness association diagnostic |
| `STAGE13_REPORT.txt` | Completion and scientifically supported next steps |

Only site-level genetic data and sample IDs are included in these outputs; public metadata may include genome-wide callability and IDs. Review them before sharing.

### What is *not* claimed

- No genome-wide population structure, ancestry, migration, kinship, IBD, identity-by-state, LD decay or genome-wide selection scan.
- No proof that different source releases are responsible for post-2015 missingness.
- No alteration of GT fields; no conversion of missing genotype cells to reference alleles.
- No final statistical significance or biological inference from diagnostic PCs.

**Next step after obtaining the Pf7/Pf8 crosswalk and suitable full-genome genotype sources:** harmonize sample IDs and per-sample callsets, use high-quality genome-wide core-region markers away from resistance-target selection, evaluate COI/mixed infections, exclude low-quality/mismatched samples, then compute LD-pruned PCA/relatedness and test sensitivity of Stage 12 findings to properly derived structure covariates.
