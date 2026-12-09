# Marker genotype audit

Exact marker REF/ALT record matching, genotype classification, read-depth filtering and codon representation. Absent records are not counted as reference.

## Inputs and execution

Requires authorised VCF and exact-marker, linked metadata and representative-assignment tables. The actual-data regression test additionally requires the corresponding reference count tables.

## Source files

- [`audit_markers.py`](audit_markers.py)
- [`run_stage18_markers.slurm`](run_stage18_markers.slurm)
- [`test_marker_audit.py`](test_marker_audit.py)

See the [execution layout](../../docs/execution-layout.md) and [input data dictionary](../../docs/input_data_dictionary.md) for the required workspace and data-access conditions.
