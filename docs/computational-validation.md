# Computational validation

The computational workflows support the analysis of 22 candidate antimalarial resistance genes. The manuscript aggregate verification script is provided separately as [Supplementary Code 1](../Supplementary_Code_1.py).

## Validation checks

| Component | Verification | Status |
| --- | --- | --- |
| Workflow package | SHA-256 manifest and repository file-tree comparison | Passed |
| Stage 16 | Synthetic genotype-relatedness analysis, cohort summaries and duplicate-pair detection | Passed |
| Stage 17 | Synthetic direct-match chains, representative selection, FST and PCA comparison with independent SVD | Passed |
| Stage 18 | K13 marker-count regression test using the target VCF and reference count tables | Requires authorised inputs |
| Supplementary Code 1 | Selected aggregate manuscript analyses | Requires final supplementary tables |

Synthetic tests establish implementation behaviour on fixtures, not independent verification of all manuscript findings.

## Input requirements

The workflow requires authorised genomic variant data, the study sample roster and linked metadata, target intervals, reference/annotation information, site and depth filters, and stage-specific configuration files. The Stage 18 marker test additionally requires the target VCF archive, marker input tables and the Stage 18 K13 era results. These inputs must not be assumed to be included in this code-only repository.

## Reproducibility requirements

Before release, reconcile the workflow with the final manuscript and supplementary tables, verify the WHO molecular-marker annotation workflow, provide portable path configuration and documented software versions, and resolve any missing non-restricted configuration files. Check data access and redistribution conditions before sharing inputs. No full end-to-end rerun or final scientific validation is claimed here.
