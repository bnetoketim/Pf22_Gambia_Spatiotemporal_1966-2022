# Computational validation

The repository provides analytical source code, deterministic synthetic tests and an aggregate statistical verification script.

## Verified computational checks

| Component | Verification |
|---|---|
| Source integrity | SHA-256 source-manifest verification and Git file-identity comparison after reorganisation; the manifest records the current analytical source files. |
| Source syntax | 50 Python files parsed successfully using the Python 3.9 grammar; 11 shell/Slurm scripts passed Bash syntax checks. |
| Genotype handling | Synthetic sample linkage, pure/mixed/missing genotype classification and minimum-depth filtering passed. |
| Genetic relatedness | Synthetic test passed for four cohorts, duplicate-pair detection, eight summary rows, expected figure exports and known opposing fixed alleles. |
| Relatedness sensitivity | Synthetic direct-match chains, representative selection, matched-support FST, PCA against independent SVD and figure exports passed. |
| Multiple-testing adjustment | Benjamini–Hochberg adjustment agreed with statsmodels on a synthetic test vector including tied and extreme p-values. |

The tests were rerun on 9 December 2026 using Python 3.13.5, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0 and matplotlib 3.10.8. This test environment is distinct from the original study runtime.

## Running the tests

From the repository root:

```bash
python example_data/check_example.py
python 06_genetic_relatedness/relatedness_estimation/local/test_synthetic.py
python 06_genetic_relatedness/relatedness_sensitivity/local/test_synthetic.py
```

## Study-level verification

[Supplementary Code 1](../Supplementary_Code_1.py) verifies selected aggregate manuscript analyses using the corresponding supplementary tables. The marker-genotype regression test requires the authorised candidate-gene VCF and reference count tables.

The checks above establish source integrity and implementation behaviour on synthetic fixtures; they do not constitute an independent end-to-end reproduction of all study results. Study-level reruns require the authorised inputs described in [data availability](data_availability.md) and [input formats](input_data_dictionary.md).
