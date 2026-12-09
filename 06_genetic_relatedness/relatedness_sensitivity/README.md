# Relatedness sensitivity

Representative selection based on direct genetic similarity and corresponding sensitivity of candidate-variant prevalence, differentiation and PCA.

## Inputs and execution

Requires relatedness outputs, candidate-gene summaries and genotype-panel exports. Stage-local helper modules are retained for their import dependencies.

## Source files

- [`local/check_stage12_signals.py`](local/check_stage12_signals.py)
- [`local/integrate_target_prevalence.py`](local/integrate_target_prevalence.py)
- [`local/refit_structure.py`](local/refit_structure.py)
- [`local/render_signal_sensitivity.py`](local/render_signal_sensitivity.py)
- [`local/select_representatives.py`](local/select_representatives.py)
- [`local/stage16_reader.py`](local/stage16_reader.py)
- [`local/test_synthetic.py`](local/test_synthetic.py)

See the [execution layout](../../docs/execution-layout.md) and [input data dictionary](../../docs/input_data_dictionary.md) for the required workspace and data-access conditions.
