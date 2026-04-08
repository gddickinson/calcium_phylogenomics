"""
Tests for gene family evolution analysis.
"""

import sys
import os
import pytest
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))

from gene_family_evolution import (
    GeneFamilyProfile,
    ExpansionContractionAnalyzer,
    CladSpecificAnalyzer,
    EvolutionaryRateAnalyzer,
)


@pytest.fixture
def cpk_counts():
    """Example CPK gene copy numbers."""
    return {
        'CHLRE': 2,
        'MARPO': 15,
        'SELMO': 18,
        'PICAB': 25,
        'AMBTR': 28,
        'ORYSA': 31,
        'ARATH': 34,
    }


@pytest.fixture
def species_to_clade():
    return {
        'CHLRE': 'Chlorophyta',
        'MARPO': 'Bryophytes',
        'SELMO': 'Lycophytes',
        'PICAB': 'Gymnosperms',
        'AMBTR': 'Basal_Angiosperms',
        'ORYSA': 'Monocots',
        'ARATH': 'Eudicots',
    }


class TestGeneFamilyProfile:
    """Test GeneFamilyProfile dataclass."""

    def test_mean_copy_number(self, cpk_counts):
        profile = GeneFamilyProfile(
            family_id="CPK",
            family_name="CPK",
            copy_numbers=cpk_counts,
        )
        assert profile.mean_copy_number == pytest.approx(np.mean(list(cpk_counts.values())))

    def test_variance(self, cpk_counts):
        profile = GeneFamilyProfile(
            family_id="CPK",
            family_name="CPK",
            copy_numbers=cpk_counts,
        )
        assert profile.variance == pytest.approx(np.var(list(cpk_counts.values())))

    def test_max_copy_number(self, cpk_counts):
        profile = GeneFamilyProfile(
            family_id="CPK",
            family_name="CPK",
            copy_numbers=cpk_counts,
        )
        species, count = profile.get_max_copy_number()
        assert species == 'ARATH'
        assert count == 34

    def test_expansion_score_positive(self, cpk_counts):
        profile = GeneFamilyProfile(
            family_id="CPK",
            family_name="CPK",
            copy_numbers=cpk_counts,
        )
        assert profile.get_expansion_score() > 1.0

    def test_empty_copy_numbers(self):
        profile = GeneFamilyProfile(
            family_id="empty",
            family_name="empty",
            copy_numbers={},
        )
        assert profile.mean_copy_number == 0.0
        species, count = profile.get_max_copy_number()
        assert species is None


class TestExpansionDetection:
    """Test expansion/contraction detection."""

    def test_detects_expansions(self, cpk_counts):
        expansions = ExpansionContractionAnalyzer.detect_expansions(
            cpk_counts, ancestral_count=2, fold_change_threshold=2.0
        )
        # All species with >= 4 copies should be expanded
        expanded_species = {sp for sp, _ in expansions}
        assert 'ARATH' in expanded_species
        assert 'ORYSA' in expanded_species
        assert 'CHLRE' not in expanded_species  # 2 copies, threshold is 4

    def test_no_expansions_high_threshold(self, cpk_counts):
        expansions = ExpansionContractionAnalyzer.detect_expansions(
            cpk_counts, ancestral_count=2, fold_change_threshold=20.0
        )
        assert len(expansions) == 0

    def test_detect_contractions(self):
        counts = {'A': 5, 'B': 1, 'C': 3}
        contractions = ExpansionContractionAnalyzer.detect_contractions(
            counts, ancestral_count=4
        )
        contracted_species = {sp for sp, _ in contractions}
        assert 'B' in contracted_species
        assert 'C' in contracted_species
        assert 'A' not in contracted_species


class TestCladSpecificAnalyzer:
    """Test clade-specific analysis."""

    def test_expansion_test_returns_dict(self, cpk_counts, species_to_clade):
        result = CladSpecificAnalyzer.test_clade_expansion(
            cpk_counts, species_to_clade, 'Eudicots'
        )
        assert 'mean_in_clade' in result
        assert 'mean_out_clade' in result
        assert 'clade' in result
        assert result['clade'] == 'Eudicots'

    def test_single_species_clade_no_pvalue(self, cpk_counts, species_to_clade):
        """Single-species clade cannot do statistical test."""
        result = CladSpecificAnalyzer.test_clade_expansion(
            cpk_counts, species_to_clade, 'Eudicots'
        )
        # Eudicots has only 1 species (ARATH), so p_value should be None
        assert result['p_value'] is None


class TestEvolutionaryRates:
    """Test birth-death rate calculation."""

    def test_rates_positive(self, cpk_counts):
        branch_lengths = {sp: 0.5 for sp in cpk_counts}
        rates = EvolutionaryRateAnalyzer.calculate_birth_death_rates(
            cpk_counts, branch_lengths, ancestral_count=2
        )
        assert rates['birth_rate'] >= 0
        assert rates['death_rate'] >= 0
        assert rates['total_change'] > 0

    def test_zero_branch_lengths(self, cpk_counts):
        branch_lengths = {}  # No branches
        rates = EvolutionaryRateAnalyzer.calculate_birth_death_rates(
            cpk_counts, branch_lengths, ancestral_count=2
        )
        assert rates['birth_rate'] == 0
        assert rates['death_rate'] == 0
