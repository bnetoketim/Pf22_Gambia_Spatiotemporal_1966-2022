# Genome-wide variant extraction

Extraction of nuclear PASS biallelic SNPs for the study roster, with sample and sentinel-genotype integrity checks.

## Inputs and execution

The preflight, extraction and postflight modules require the complete parent VCF, authorised roster and reference/QC manifests. HPC execution uses Slurm; local scripts prepare inputs and verify extracted outputs.

## Source files

- [`hpc/01_preflight_parent.py`](hpc/01_preflight_parent.py)
- [`hpc/02_extract_study_genomewide.py`](hpc/02_extract_study_genomewide.py)
- [`hpc/run_stage14_hpc.slurm`](hpc/run_stage14_hpc.slurm)
- [`local/03_postflight.py`](local/03_postflight.py)
- [`local/plot_crosswalk.py`](local/plot_crosswalk.py)
- [`local/prepare_stage14.py`](local/prepare_stage14.py)
- [`run_stage14_mac.sh`](run_stage14_mac.sh)

See the [execution layout](../../docs/execution-layout.md) and [input data dictionary](../../docs/input_data_dictionary.md) for the required workspace and data-access conditions.
