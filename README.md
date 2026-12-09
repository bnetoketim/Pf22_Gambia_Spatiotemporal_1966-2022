# Spatiotemporal variation in candidate antimalarial resistance genes in Gambian *Plasmodium falciparum*, 1966–2022

Computational workflows for the study of 22 candidate antimalarial resistance genes in Gambian *Plasmodium falciparum* (1966–2022).

## Analytical workflows

| Component | Scope |
|---|---|
| [Data preparation](01_data_preparation/) | Single-callset extraction of all 22 nuclear candidate genes, and separate genome-wide variant extraction for population structure. |
| [Variant quality control](02_variant_quality_control/) | Genotype/metadata QC, callability, depth sensitivity, all-gene summaries, comparability and source ascertainment. |
| [Temporal analyses](03_temporal_analyses/) | Historical robustness, treatment-era contrasts and variant-frequency synthesis. |
| [Spatial analyses](04_spatial_analyses/) | Matched geographical and temporal comparisons. |
| [Population structure](05_population_structure/) | Targeted-panel technical diagnostics and shared-site genome-wide PCA. |
| [Genetic relatedness](06_genetic_relatedness/) | Genotype export, pairwise similarity and relatedness sensitivity analyses. No independent haplotype workflow has been confirmed. |
| [Resistance-marker assessment](07_resistance_marker_assessment/) | Marker genotype audit. The October 2026 WHO compendium cross-reference implementation still requires independent source verification. |
| [Statistical validation](08_statistical_validation/) | Model feasibility and robustness. Selected aggregate manuscript checks are provided separately in Supplementary_Code_1.py. |
| [Figures and tables](09_figures_and_tables/) | Dedicated visualization and review scripts; tightly coupled figure-generation routines remain with their analytical modules. |

## Study callset

All 22 nuclear targets are analysed from one indexed VCF, `Pf22_TARGETS_1969.vcf.gz`, containing 1,969 study isolates and 8,011 interval-overlapping records. Downstream annotation QC identifies 6,320 gene-ID-supported records. The single-pass extraction originally queried 23 intervals; no mitochondrial variant records were recovered, and CYTB was excluded from the final nuclear-gene manifest. The finalisation script copies the indexed nuclear callset without modifying genotypes and checks sample identity and record counts. Separate gene-specific extraction is not required. Genome-wide extraction is a complementary workflow for population structure.

## Supplementary Code 1

[Supplementary_Code_1.py](Supplementary_Code_1.py) verifies selected aggregate statistical analyses, including temporal Fisher exact tests, Benjamini–Hochberg adjustments, later-only detection screens, project-standardised contrasts, named-marker counts and Sanger aggregates.

Run with Python 3, NumPy, pandas and SciPy using the approved manuscript supplementary data:

```bash
python Supplementary_Code_1.py /path/to/Supplementary_Data
```

Expected TSV prefixes: `05_`, `20_`, `07_`, `21_`, `22_`, `13a_`, and `17_Sanger`. Use one matching final file per prefix.

## Execution and validation

The repository organises the selected source code by scientific purpose. The analytical source bytes are unchanged. Some scripts and their accompanying instructions still refer to their original execution directories and input paths; consult the [execution layout crosswalk](docs/execution-layout.md) before running them. End-to-end portability and final manuscript agreement have not yet been validated. See [validation criteria](docs/release-checklist.md).

Check selected source-file integrity from the repository root with `shasum -a 256 -c docs/workflow_SHA256SUMS.txt` (or `sha256sum -c docs/workflow_SHA256SUMS.txt` on Linux).

## Software environment

Install the source-derived Python dependency list with `python -m pip install -r requirements.txt`. This is not a frozen environment; see [software environment](docs/software-environment.md) for scope, external tools and validation limitations.

## Data access and citation

MalariaGEN Pf7 is publicly available. The merged study callset also includes non-public contributions; access to those data is governed by the source studies and their custodians. Requests may be directed to the manuscript corresponding author. Raw genomic data and individual-level metadata are not distributed here.

See [citation metadata](CITATION.cff) for the associated manuscript citation (unpublished) and [licensing status](LICENSE). The repository has not yet received public-release approval or a final versioned release.
