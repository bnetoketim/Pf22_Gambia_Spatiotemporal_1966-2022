# Candidate-gene extraction

The single-pass extractor subsets the complete parent VCF to the study sample roster and requested target intervals. The initial interval list includes 23 targets; the finalisation script retains the 22-nuclear-gene manifest because no mitochondrial records were recovered. It checks 1,969 samples, 8,011 interval records and genotype preservation. The resulting indexed callset is Pf22_TARGETS_1969.vcf.gz.

## Inputs and execution

Input: complete plain-text parent VCF, original target interval table, study roster and historical allele audit table. The extractor uses bgzip/tabix or BCFtools. Run the preflight mode before extraction, then the Slurm launcher and finalisation script.

## Source files

- [`extract_23_targets.py`](extract_23_targets.py)
- [`finalize_Pf22_results_v2.sh`](finalize_Pf22_results_v2.sh)
- [`run_Pf23.slurm`](run_Pf23.slurm)

See the [execution layout](../../docs/execution-layout.md) and [input data dictionary](../../docs/input_data_dictionary.md) for the required workspace and data-access conditions.
