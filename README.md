# Spatiotemporal variation in candidate antimalarial resistance genes in Gambian *Plasmodium falciparum*, 1966-2022

Computational workflows for the study of 22 nuclear candidate antimalarial resistance genes in 1,969 Gambian *Plasmodium falciparum* isolates sampled between 1966 and 2022.

## Analytical workflows

| Component | Scope |
|---|---|
| [Data preparation](01_data_preparation/) | Unified candidate-gene VCF extraction and separate genome-wide SNP extraction. The candidate-gene callset covers all 22 nuclear targets. |
| [Variant quality control](02_variant_quality_control/) | Sample and variant integrity, genotype callability, read-depth sensitivity, annotation support, comparability and ascertainment. |
| [Temporal analyses](03_temporal_analyses/) | Historical and treatment-era variant prevalence, robustness analyses and variant-frequency contrasts. |
| [Spatial analyses](04_spatial_analyses/) | Regional comparisons and matched spatiotemporal analyses. |
| [Population structure](05_population_structure/) | Targeted-panel technical diagnostics and shared-site genome-wide PCA with LD sensitivity. |
| [Genetic relatedness](06_genetic_relatedness/) | Pairwise genetic similarity, representative selection, conditional differentiation and sensitivity analyses. |
| [Resistance-marker assessment](07_resistance_marker_assessment/) | Exact marker-genotype audit and codon representation. Non-detection of a variant record does not imply wild-type status. |
| [Statistical validation](08_statistical_validation/) | Exploratory model feasibility and robustness, complemented by the manuscript aggregate verification script. |
| [Figures and tables](09_figures_and_tables/) | Analytical figure generation, PCA diagnostics and resistance-marker visualization. |

## Study callset

Candidate-gene analyses use a single indexed study VCF, `Pf22_TARGETS_1969.vcf.gz`, comprising 8,011 interval-overlapping records. Downstream annotation quality control identifies 6,320 gene-ID-supported records. The genome-wide SNP callset supports complementary population-structure and genetic-relatedness analyses.

## Supplementary Code 1

[Supplementary_Code_1.py](Supplementary_Code_1.py) reproduces selected aggregate statistical analyses, including temporal Fisher exact tests, Benjamini–Hochberg adjustments, later-only detection screens, project-standardised contrasts, named-marker counts and Sanger aggregate consistency checks.

Install Python dependencies and supply the corresponding manuscript supplementary tables:

```bash
python -m pip install -r requirements.txt
python Supplementary_Code_1.py /path/to/Supplementary_Data
```

## Example inputs and computational validation

[Example data](example_data/) demonstrate the metadata and VCF formats using synthetic samples. Run the associated checks with:

```bash
python example_data/check_example.py
```

See [computational validation](docs/computational-validation.md) for test coverage and commands, [software environment](docs/software-environment.md) for dependencies, and [execution layout](docs/execution-layout.md) for workspace conventions. The existing analytical launchers require the corresponding authorised inputs and execution paths.

## Data availability and citation

The MalariaGEN Pf7 dataset is publicly available. The study-specific merged callset includes non-public contributions, for which access is governed by the contributing studies and data custodians. Requests for access may be directed to the corresponding author.

See [data availability](docs/data_availability.md), [input data dictionary](docs/input_data_dictionary.md), [citation metadata](CITATION.cff) and [licensing status](LICENSE).
