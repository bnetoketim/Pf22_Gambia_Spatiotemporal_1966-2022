# All-gene variant summaries

Descriptive genotype and carrier summaries for all 6,320 gene-ID-supported variants across all 22 nuclear genes, with common genotype rules.

## Inputs and execution

Requires the master target VCF, target intervals, linked metadata and depth-sensitivity tables. The R launcher runs the Python computation and reference figure routine.

## Source files

- [`compute_stage5_all22.py`](compute_stage5_all22.py)
- [`render_reference_figures.py`](render_reference_figures.py)
- [`run_Pf22_Stage5_v2.R`](run_Pf22_Stage5_v2.R)

See the [execution layout](../../docs/execution-layout.md) and [input data dictionary](../../docs/input_data_dictionary.md) for the required workspace and data-access conditions.
