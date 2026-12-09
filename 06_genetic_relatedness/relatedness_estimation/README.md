# Genetic relatedness estimation

Pairwise genetic similarity, joint genotype support and conditional differentiation from shared-site panels.

## Inputs and execution

Requires the genome-wide PCA panel exports and sample-group tables. The local synthetic test verifies expected pairwise distances and differentiation.

## Source files

- [`hpc/export_stage16.py`](hpc/export_stage16.py)
- [`hpc/run_stage16.slurm`](hpc/run_stage16.slurm)
- [`local/analyze_stage16.py`](local/analyze_stage16.py)
- [`local/test_synthetic.py`](local/test_synthetic.py)

See the [execution layout](../../docs/execution-layout.md) and [input data dictionary](../../docs/input_data_dictionary.md) for the required workspace and data-access conditions.
