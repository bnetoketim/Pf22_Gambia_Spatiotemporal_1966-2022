# Shared-site genome-wide PCA

Genome-wide shared-site callability screening and LD-pruned PCA, including depth-filtered and recorded-genotype sensitivity analyses.

## Inputs and execution

Requires the genome-wide nuclear SNP VCF, metadata and cohort definitions. The HPC launcher uses PLINK 2; the local plotting routine reads analytical reports.

## Source files

- [`hpc/run_stage15.py`](hpc/run_stage15.py)
- [`hpc/run_stage15.slurm`](hpc/run_stage15.slurm)
- [`local/plot_stage15.py`](local/plot_stage15.py)

See the [execution layout](../../docs/execution-layout.md) and [input data dictionary](../../docs/input_data_dictionary.md) for the required workspace and data-access conditions.
