"""Regression tests for two bugs in gene_family_evolution.py (see SESSION_LOG.md, 2026-11-12).

1. calculate_birth_death_rates measured change only on species with a branch length but split it into births and
   deaths using every species, and dropped the 'total_change'/'total_time' keys on its early return (the GUI and the
   example workflow read them, so they raised KeyError).
2. test_enrichment built the 2x2 table from category families that are not in all_families, giving negative or wrong
   cells (scipy then raised or returned a wrong p-value).
"""
import os
import sys

import pytest
from scipy import stats

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))

from gene_family_evolution import EvolutionaryRateAnalyzer, FunctionalEnrichmentAnalyzer  # noqa: E402

KEYS = {'birth_rate', 'death_rate', 'net_rate', 'total_change', 'total_time'}


def test_birth_death_ignores_species_without_branch_length():
    counts = {'A': 5, 'B': 0, 'C': 0}           # B and C contract but have no branch length
    rates = EvolutionaryRateAnalyzer.calculate_birth_death_rates(counts, {'A': 2.0}, ancestral_count=1)
    # Only A is measured: 4 genes gained over 2.0 -> all births.
    assert rates['birth_rate'] == pytest.approx(2.0)
    assert rates['death_rate'] == pytest.approx(0.0)
    assert rates['total_change'] == 4 and rates['total_time'] == pytest.approx(2.0)


@pytest.mark.parametrize("branches,counts", [({}, {'A': 3}), ({'A': 1.0}, {'A': 1})])
def test_birth_death_always_returns_all_keys(branches, counts):
    rates = EvolutionaryRateAnalyzer.calculate_birth_death_rates(counts, branches, ancestral_count=1)
    assert set(rates) == KEYS


def test_enrichment_ignores_category_families_outside_the_universe():
    expanded = ['CPK', 'CBL']
    all_families = ['CPK', 'CBL', 'GLR', 'ACA']
    cats = {'Sensor': ['CPK', 'CBL', 'CML', 'CIPK', 'CaM']}   # CML, CIPK, CaM are not in all_families
    df = FunctionalEnrichmentAnalyzer.test_enrichment(expanded, all_families, cats)
    row = df.iloc[0]
    expected = stats.fisher_exact([[2, 0], [0, 2]], alternative='greater')
    assert row['p_value'] == pytest.approx(expected.pvalue)
    assert row['n_category'] == 2
