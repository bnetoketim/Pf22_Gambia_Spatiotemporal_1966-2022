# Pf22 Stage 1 — analytical QC and metadata integration (v1)

This is a **read-only audit** of the already finalised 22-nuclear-gene study VCF. It does not re-extract the parent VCF or alter the 8,011-site VCF. No site is discarded, no allele frequency is calculated and no provisional QC threshold is adopted as final.

## Installation / folder layout

Your existing work directory should be:

```
~/Documents/non_conventional_manuscript/plasmodium/
    Pf22_results_v2/
        Pf22_TARGETS_1969.vcf.gz
        Pf22_TARGETS_1969.vcf.gz.tbi
        Pf22_study_samples_1969.txt
        Pf22_target_intervals.tsv
        Pf22_variant_catalog_study_QC.tsv
    metadata.xlsx                  # if available (or metadata.csv / metadata.tsv)
    Pf22_Stage1_QC_Metadata_v1/
        audit_pf22_vcf.py
        run_Pf22_Stage1.R
```

The existing VCF is **already restricted to the 1,969 study samples**. The metadata join is to establish collection-year/period and region, not to remove the original 2,500 non-study samples again.

## Run on the Mac (R or Terminal)

Open Terminal:

```bash
cd "$HOME/Documents/non_conventional_manuscript/plasmodium/"
Rscript Pf22_Stage1_QC_Metadata_v1/run_Pf22_Stage1.R
```

The R launcher runs a Python 3 standard-library-only streaming VCF audit. If `metadata.xlsx` is available, the R script needs package `readxl`:

```r
install.packages("readxl")
```

If metadata is located elsewhere, use its full path:

```bash
export PF22_METADATA_FILE="$HOME/Documents/non_conventional_manuscript/plasmodium/your_actual_metadata.xlsx"
Rscript Pf22_Stage1_QC_Metadata_v1/run_Pf22_Stage1.R
```

If the metadata sheet is not the first one, set `PF22_METADATA_SHEET`, for example `export PF22_METADATA_SHEET="2"`.

If your metadata columns have nonstandard names, the script will stop and write `metadata_original_column_names.txt`. Then set the three **exact names as present in that file**:

```bash
export PF22_METADATA_SAMPLE_COLUMN="Sample_ID"
export PF22_METADATA_TIME_COLUMN="Year"
export PF22_METADATA_REGION_COLUMN="Region"
Rscript Pf22_Stage1_QC_Metadata_v1/run_Pf22_Stage1.R
```

Those are example header names; do not substitute them unless they actually occur in your metadata file. The script will never silently infer a year or region from a VCF sample ID.

## Output files

In `Pf22_Stage1_QC_Metadata_v1/results/`:

- `VCF_STAGE1_QC_REPORT.txt`: independent audit of complete VCF, exact genotype-catalogue agreement.
- `variant_qc_verified.tsv`: variant-wise call status and source annotation support.
- `sample_qc_1969.tsv`: sample-wise called/missing, reference-only, ALT-only and mixed genotype counts.
- `gene_sample_qc_annotated_sites.tsv`: per sample × gene QC **only for target-gene-ID supported variants** (not intergenic overlaps).
- `exploratory_filter_sensitivity.tsv`: sensitivity table; thresholds are **illustrative only**.
- `catalog_discrepancies.tsv`: discrepancies relative to source QC catalogue (must be empty).
- `metadata_original_column_names.txt`: exact original headers (only when metadata found).
- `metadata_linked_1969.tsv`: one-to-one metadata link (only when metadata found and identifiers valid).
- `sample_metadata_genotype_qc_1969.tsv`: joined per-sample QC.
- `time_region_genotype_QC.tsv`: descriptive GT completeness by time/region.
- `gene_time_region_genotype_QC.tsv`: GT completeness by gene and time/region.
- `METADATA_JOIN_STATUS.txt`: records whether full metadata integration passed or is pending.

## Precomputed independent QC

The package includes `reference_QC_from_uploaded_VCF/`, computed against the exact user-uploaded `Pf22_results_v2.zip` (VCF SHA256 `947c2fb95aa51e0f52a682e51794c6acb85fc5137df62b53e10a549c8c9813fb`). It contains the verified baseline genotype QC tables, ready for review. The R/Python workflow independently regenerates these tables on your Mac in `results/` and adds metadata outputs if the original metadata file is available.

## Interpretation and limitations

1. Every site in the source VCF was already `FILTER=PASS`, but site PASS alone is not sample genotype QC.
2. Calls such as `0/1` are preserved and counted **mixed**, not automatically converted to a haploid alternate-allele dosage. Partial calls `0/.` are counted missing.
3. This first-pass QC does not enforce depth (DP), allelic balance (AD), genotype quality (GQ/RGQ), per-site thresholds, population-genetic assumptions, time bins or association models. Those require methodological decisions after reviewing the results.
4. Only 6,320 interval records have target-gene-ID annotation support. Avoid calling all 8,011 variants gene-specific changes.
5. PX1 E1023G at chromosome 7 position 895277 A>G is absent from this source; do not treat its absence as `0/0`. Its eventual handling should be documented after independent review of Martha's data.
6. CYTB remains outside the 22-nuclear-gene scope. The output never asserts that mitochondrial variants are absent biologically.
7. Year/region metadata values are preserved exactly as provided. A `1966-1971` collection period is **not** silently treated as a numeric sample year. Missing metadata is flagged, not silently discarded.

## Suggested next handoff

Zip the `results/` folder **without including the large VCF** and share it for review; metadata is needed to interpret sampling imbalances before selecting final variants for modelling.
