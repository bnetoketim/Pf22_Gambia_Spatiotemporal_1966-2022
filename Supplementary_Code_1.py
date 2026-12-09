"""Reproduce selected aggregate analyses for the Gambian 1966–2022 series.

Usage: python Supplementary_Code_1.py [path/to/Supplementary_Data]
Dependencies: Python 3, numpy, pandas, scipy.
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact


def read(directory, name):
    return pd.read_csv(next(directory.glob(name + '*')), sep='\t')


def adjust_bh(pvalues):
    pvalues = np.asarray(pvalues, dtype=float)
    order = np.argsort(pvalues)
    ranks = np.arange(1, len(pvalues) + 1)
    back = np.minimum.accumulate((len(pvalues) * pvalues[order] / ranks)[::-1])[::-1]
    adjusted = np.empty(len(pvalues))
    adjusted[order] = np.minimum(back, 1)
    return adjusted


def period_tests(directory):
    tests = read(directory, '05_')
    summary = read(directory, '20_').set_index('contrast')
    catalogue = read(directory, '07_')
    for name, group in tests.groupby('contrast'):
        p = []
        for site in group.itertuples():
            counts = [[site.k_earlier, site.n_earlier - site.k_earlier],
                      [site.k_later, site.n_later - site.k_later]]
            p.append(fisher_exact(counts, alternative='two-sided').pvalue)
        q = adjust_bh(p)
        np.testing.assert_allclose(p, group.fisher_p, rtol=1e-8, atol=1e-13)
        np.testing.assert_allclose(q, group.BH_q, rtol=1e-8, atol=1e-13)
        assert len(group) == summary.at[name, 'tested_missense']
        assert sum(q < .05) == summary.at[name, 'BH_lt_005']
        print(f'{name}: {len(group)} tests, {sum(q < .05)} with adjusted p<0.05')
    pooled = tests[tests.contrast == 'legacy_era']
    pure = pooled[(pooled.k_earlier == 0) & (pooled.k_later >= 5)]
    supported = pure[(pure.recorded_carrier_k_earlier == 0) &
                     pure.recorded_carrier_adequate_support &
                     pure.DP5_carrier_adequate_support]
    assert set(supported.site_id) == set(catalogue.site_id)
    retained = supported[(supported.within_cell_1pct_k_earlier == 0) &
                         (supported.within_cell_1pct_k_later >= 5) &
                         supported.within_cell_1pct_adequate_support]
    assert (len(pure), len(supported), len(retained)) == (35, 17, 8)
    print('Pooled sites detected only later: 35 pure, 17 supported, 8 retained after screening.')
    return tests[tests.contrast == 'western_strict'].set_index('site_id')


def project_comparison(directory, eligible):
    counts = read(directory, '21_')
    assert (counts[['pure_reference', 'pure_alternate', 'mixed',
                    'missing_or_below_depth']].sum(axis=1) == counts.sampled).all()
    np.testing.assert_array_equal(counts.evaluable_pure, counts.pure_reference + counts.pure_alternate)
    earlier, later = '1966–2001', '2014–2022'
    west = counts[(counts.region == 'Western') & counts.period.isin([earlier, later])]
    for period, suffix in [(earlier, 'earlier'), (later, 'later')]:
        total = west[west.period == period].groupby('site_id')[['pure_alternate', 'evaluable_pure']].sum()
        np.testing.assert_array_equal(total.loc[eligible.index, 'pure_alternate'], eligible['k_' + suffix])
        np.testing.assert_array_equal(total.loc[eligible.index, 'evaluable_pure'], eligible['n_' + suffix])
    shared = set(west.loc[west.period == earlier, 'project']) & set(west.loc[west.period == later, 'project'])
    cells = west[west.project.isin(shared) & west.site_id.isin(eligible.index)].copy()
    cells['prevalence'] = cells.pure_alternate / cells.evaluable_pure
    cells['adequate'] = (cells.evaluable_pure >= 10) & (cells.evaluable_pure >= 0.8 * cells.sampled)
    adequate = cells.groupby('site_id').adequate.all()
    pivot = cells.pivot(index=['site_id', 'project'], columns='period', values='prevalence')
    sizes = cells[cells.period == earlier].groupby('project').sampled.first()
    differences = 100 * (pivot[later] - pivot[earlier])
    standardised = differences.mul(sizes / sizes.sum(), level='project').groupby('site_id').sum()
    reported = read(directory, '22_').set_index('site_id').loc[adequate.index]
    np.testing.assert_array_equal(reported.adequate_in_all_four_cells, adequate)
    np.testing.assert_allclose(reported.project_standardised_delta_pp,
                               standardised.where(adequate), atol=1e-6, equal_nan=True)
    assert len(reported) == 69 and adequate.sum() == 65
    print(reported.loc[reported.substitution.isin(['H24L', 'D1956N']),
                       ['gene', 'substitution', 'project_standardised_delta_pp']].to_string(index=False))


def marker_counts(directory):
    marker = read(directory, '13a_')
    gly = marker[(marker.marker == 'A437G') & (marker.outcome == 'pure') & (marker.depth == 5) & marker.group.isin(['strict_pre_ACT', 'transition_2008', 'ACT_era'])]
    assert (gly.named_marker_numerator == gly.n_ref).all() and len(gly) == 3
    survey = read(directory, '17_Sanger')
    for name, group in survey.groupby('marker'):
        pooled = group[group.site == 'Combined'].iloc[0]
        sites = group[group.site != 'Combined']
        assert sites.positive.sum() == pooled.positive and sites.evaluable.sum() == pooled.evaluable
        np.testing.assert_allclose(group.positive / group.evaluable, group.proportion)
    print('Named 437G residue counts and all two-site Sanger aggregates agree.')


if __name__ == '__main__':
    source = Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).parent / 'Supplementary_Data'
    eligible = period_tests(source)
    project_comparison(source, eligible)
    marker_counts(source)
