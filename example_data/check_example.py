"""Validate synthetic metadata linkage, genotype classification and BH adjustment."""
import csv
import importlib.util
from pathlib import Path

import numpy as np
from statsmodels.stats.multitest import multipletests

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, ROOT / path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


qc = load('qc', '02_variant_quality_control/genotype_and_metadata_qc/audit_pf22_vcf.py')
marker = load('marker', '07_resistance_marker_assessment/marker_genotype_audit/audit_markers.py')
stat = load('stat', 'Supplementary_Code_1.py')
with (HERE / 'metadata_template.tsv').open() as handle:
    metadata = list(csv.DictReader(handle, delimiter='\t'))
with (HERE / 'synthetic_example.vcf').open() as handle:
    lines = [line.rstrip('\n').split('\t') for line in handle if not line.startswith('##')]
assert [row['sample_id'] for row in metadata] == lines[0][9:]
assert len({row['sample_id'] for row in metadata}) == 4
expected_gt = [[1, 2, 3, 0], [2, 1, 2, 3]]
expected_dp5 = [['ref', 'alt', 'mixed', 'missing'], ['missing', 'ref', 'alt', 'missing']]
assert len(lines) - 1 == len(expected_gt) == len(expected_dp5)
for row, gt, dp5 in zip(lines[1:], expected_gt, expected_dp5):
    assert [qc.classified_gt(cell) for cell in row[9:]] == gt
    assert [marker.state(cell, row[8].split(':'), 5) for cell in row[9:]] == dp5
p = np.array([0.01, 0.2, 0.01, 0.03, 0.9, 1.0])
np.testing.assert_allclose(stat.adjust_bh(p), multipletests(p, method='fdr_bh')[1])
print('PASS: synthetic metadata linkage, genotype classification, DP5 filtering and BH adjustment.')
