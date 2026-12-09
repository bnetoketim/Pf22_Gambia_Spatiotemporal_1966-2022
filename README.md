# Pf22 Gambia: Spatiotemporal evolutionary dynamics (1966–2022)

Reproducibility resources for the study of 22 candidate antimalarial resistance genes in Gambian *Plasmodium falciparum* (1966–2022).

## Supplementary Code 1

[Supplementary_Code_1.py](Supplementary_Code_1.py) provides reproducibility checks for selected aggregate analyses reported in the manuscript.

It checks selected temporal Fisher exact tests and Benjamini–Hochberg adjustments, later-only detection screens, project-standardised contrasts, selected named-marker counts and Sanger aggregate consistency.

Run with Python 3, NumPy, pandas and SciPy, using the approved manuscript supplementary data directory:

```bash
python Supplementary_Code_1.py /path/to/Supplementary_Data
```

The script expects matching TSV files with prefixes `05_`, `20_`, `07_`, `21_`, `22_`, `13a_` and `17_Sanger`. Supply the correct versions from the final manuscript supplement; ambiguous prefix matches should be avoided. This is an aggregate verification script, not the full raw-genotype-to-results workflow. Validation against the final supplementary dataset is pending.

## Repository status

**Private preparation — not yet a validated manuscript code release.** Final workflow selection, input and configuration verification, manuscript-to-output mapping, and public-release review remain outstanding.

## Data availability

This repository is intended for code and approved supporting documentation, not unrestricted distribution of raw genomic data, individual-level metadata or controlled-access files. Obtain inputs through authorised providers and comply with the applicable access and sharing terms.

## Citation and licensing

Confirm the manuscript citation, software licence and fixed release identifier before public release. See the [release checklist](docs/release-checklist.md).
