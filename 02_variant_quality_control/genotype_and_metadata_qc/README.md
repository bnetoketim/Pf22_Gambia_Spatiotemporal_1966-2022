# Genotype and metadata QC

Independent genotype classification and catalogue reconciliation, followed by exact sample-ID metadata linkage.

## Inputs and execution

Required inputs: Pf22_TARGETS_1969.vcf.gz, Pf22_study_samples_1969.txt, Pf22_variant_catalog_study_QC.tsv, Pf22_target_intervals.tsv and authorised metadata. The R launcher supports PF22_METADATA_FILE and explicit metadata column settings.

## Source files

- [`audit_pf22_vcf.py`](audit_pf22_vcf.py)
- [`run_Pf22_Stage1.R`](run_Pf22_Stage1.R)

See the [execution layout](../../docs/execution-layout.md) and [input data dictionary](../../docs/input_data_dictionary.md) for the required workspace and data-access conditions.
