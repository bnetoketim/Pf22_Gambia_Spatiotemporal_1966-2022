# Stage 10: Sequencing/calling provenance inventory

This is a diagnostic audit, not another spatiotemporal model.

Run from your manuscript directory:

```bash
cd "$HOME/Documents/non_conventional_manuscript/plasmodium/"
python3 Pf22_Stage10_Provenance_Audit_v1/audit_provenance.py --root "$PWD"
```

Requires `openpyxl` for `metadata.xlsx` (`python3 -m pip install --user openpyxl` if absent). Reads `Pf22_results_v2/Pf22_TARGETS_1969.vcf.gz` and `metadata.xlsx`. Outputs under `Pf22_Stage10_Provenance_Audit_v1/results/`.

The output inventories VCF header provenance, FORMAT definitions, metadata columns and any potential batch/platform fields. It does **not** prove why missingness changes after 2015, and it does not select a final SNP threshold. Review any sensitive metadata values before sharing.

Also request the upstream variant calling workflow, per-sample sequencing coverage, original BAM/CRAM QC if available, and source-cohort/batch mapping. Do not infer these from the VCF alone.
