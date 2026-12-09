# Input data dictionary

## Sample metadata

The genotype/metadata QC launcher accepts Excel, CSV or TSV input. Column names may be specified explicitly using `PF22_METADATA_SAMPLE_COLUMN`, `PF22_METADATA_TIME_COLUMN` and `PF22_METADATA_REGION_COLUMN`. Set `PF22_METADATA_FILE` to the authorised metadata path.

| Field | Definition |
|---|---|
| sample_id | Unique study isolate identifier; must match the VCF sample column and study roster. |
| year | Collection year or recorded collection period. Exact years are four digits. |
| region | Recorded sampling region. Missing values are retained rather than inferred. |

The linked metadata output has fields `sample_id`, `time_value`, `year_exact` and `region`. Downstream provenance and project-standardised analyses additionally require verified source-project linkage; project membership must not be inferred from sample IDs.

## Genomic inputs

| Input | Format and requirements |
|---|---|
| Parent VCF | Complete source variant callset; original extraction expects uncompressed VCF. |
| Pf22_TARGETS_1969.vcf.gz | BGZF-compressed, indexed candidate-gene VCF with 1,969 sample columns; 8,011 interval records before annotation QC. |
| Genome-wide SNP VCF | Indexed nuclear PASS biallelic SNP callset for population structure and relatedness. |
| Study roster | One authorised sample identifier per line, matching the expected VCF header order. |
| Target intervals | Tab-separated `gene_id`, `symbol`, `chrom`, `start`, `end`, `strand`; coordinates are 1-based inclusive and must match the source reference. |
| Variant catalogue | CHROM/POS/REF/ALT record keys, target-gene annotation support, consequence and study genotype-count fields. |

VCF genotype fields are interpreted according to the relevant analysis. Mixed genotypes are retained as a distinct category; missing calls and absent variant records are not imputed as reference. Read depth is obtained from FORMAT/DP where required. The supplied examples use GT:DP and are illustrative only.

## Aggregate statistical inputs

Supplementary Code 1 expects the manuscript supplementary TSV tables with prefixes `05_`, `20_`, `07_`, `21_`, `22_`, `13a_` and `17_Sanger`. Use the final matching table for each prefix. The script defines the required column names and checks the reported statistics against the supplied counts.

Additional workflow-specific configuration and reference tables must correspond to the same authorised analysis dataset. The complete target manifest and all stage-specific configuration tables are not supplied by the synthetic examples.
