# Data preparation

- [Candidate-gene extraction](candidate_gene_extraction/): stream the complete parent VCF once, subset to the study roster, and finalise the single 22-nuclear-gene callset (`Pf22_TARGETS_1969.vcf.gz`). The initial 23-interval query included CYTB; the final nuclear target manifest excludes CYTB because no mitochondrial records were recovered.
- [Genome-wide variant extraction](genomewide_variant_extraction/): prepare the separate genome-wide SNP dataset used for population structure and relatedness.

All 22 candidate genes share the same master VCF and downstream quality-control framework. Gene-specific recovery utilities are not required for this workflow.

See the [execution layout](../docs/execution-layout.md) for original path conventions and the [validation criteria](../docs/release-checklist.md) before running the workflows.
