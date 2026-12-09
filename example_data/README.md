# Example inputs

These files contain four entirely synthetic sample identifiers and two illustrative SNP records. Coordinates, genotypes and metadata values are demonstration values, not observations from the study or validated reference alleles.

- `metadata_template.tsv`: input metadata layout accepted by the genotype/metadata QC launcher.
- `synthetic_example.vcf`: matching VCF headers and genotype/depth fields.
- `check_example.py`: exercises the study's genotype classification, depth filtering and Benjamini–Hochberg adjustment functions.

From the repository root, after installing Python dependencies, run:

```bash
python example_data/check_example.py
```

The example checks metadata/VCF sample-ID correspondence, pure/mixed/missing genotype classification, DP5 filtering and agreement of BH adjustment with statsmodels. It does not run the full study workflow, whose cohort-specific validation checks expect 1,969 isolates and the complete variant catalogue.

See [input formats](../docs/input_data_dictionary.md) and [data access](../docs/data_availability.md).
