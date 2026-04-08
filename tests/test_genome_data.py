"""
Tests for genome data module.
"""

import sys
import os
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))

from genome_data import (
    Species,
    GenomeDatabase,
    TaxonomyHelper,
    Ca2SignalingGenes,
    GeneFamily,
    create_example_database,
)


class TestSpecies:
    """Test Species dataclass."""

    def test_create_species(self):
        sp = Species(species_id="TEST", scientific_name="Test species")
        assert sp.species_id == "TEST"
        assert sp.kingdom == "Plantae"

    def test_traits(self):
        sp = Species(species_id="TEST", scientific_name="Test species")
        sp.traits = {'drought_tolerant': True}
        assert sp.has_trait('drought_tolerant')
        assert not sp.has_trait('aquatic')
        assert sp.get_trait('drought_tolerant') is True
        assert sp.get_trait('missing', 'default') == 'default'


class TestGenomeDatabase:
    """Test GenomeDatabase."""

    def test_create_example_database(self):
        db = create_example_database()
        assert len(db) == 7

    def test_get_species(self):
        db = create_example_database()
        arath = db.get_species('ARATH')
        assert arath is not None
        assert arath.scientific_name == "Arabidopsis thaliana"

    def test_get_nonexistent_species(self):
        db = create_example_database()
        assert db.get_species('NONEXISTENT') is None

    def test_get_by_clade(self):
        db = create_example_database()
        monocots = db.get_by_clade('Monocots')
        assert len(monocots) == 1
        assert monocots[0].species_id == 'ORYSA'

    def test_to_dataframe(self):
        db = create_example_database()
        df = db.to_dataframe()
        assert len(df) == 7
        assert 'species_id' in df.columns
        assert 'scientific_name' in df.columns

    def test_iteration(self):
        db = create_example_database()
        species_list = list(db)
        assert len(species_list) == 7


class TestTaxonomyHelper:
    """Test TaxonomyHelper."""

    def test_infer_clade(self):
        assert TaxonomyHelper.infer_clade('Arabidopsis') == 'Eudicots'
        assert TaxonomyHelper.infer_clade('Oryza') == 'Monocots'
        assert TaxonomyHelper.infer_clade('Chlamydomonas') == 'Chlorophyta'

    def test_infer_unknown_genus(self):
        assert TaxonomyHelper.infer_clade('UnknownGenus') is None

    def test_is_land_plant(self):
        assert TaxonomyHelper.is_land_plant('Eudicots') is True
        assert TaxonomyHelper.is_land_plant('Chlorophyta') is False

    def test_is_angiosperm(self):
        assert TaxonomyHelper.is_angiosperm('Monocots') is True
        assert TaxonomyHelper.is_angiosperm('Gymnosperms') is False


class TestCa2SignalingGenes:
    """Test Ca2+ signaling gene family catalog."""

    def test_get_all_families(self):
        families = Ca2SignalingGenes.get_all_families()
        assert len(families) > 10
        assert 'CPK' in families
        assert 'GLR' in families

    def test_get_family_category(self):
        assert Ca2SignalingGenes.get_family_category('CPK') == 'Sensor'
        assert Ca2SignalingGenes.get_family_category('GLR') == 'Channel'
        assert Ca2SignalingGenes.get_family_category('ACA') == 'Pump'
        assert Ca2SignalingGenes.get_family_category('UNKNOWN') is None


class TestGeneFamily:
    """Test GeneFamily dataclass."""

    def test_add_and_count_genes(self):
        fam = GeneFamily(family_id="CPK", name="CPK")
        fam.add_gene("ARATH", "AT1G05410")
        fam.add_gene("ARATH", "AT1G18890")
        fam.add_gene("ORYSA", "LOC_Os01g55450")
        assert fam.get_copy_number("ARATH") == 2
        assert fam.get_copy_number("ORYSA") == 1
        assert fam.get_species_count() == 2
        assert fam.get_total_genes() == 3

    def test_empty_family(self):
        fam = GeneFamily(family_id="EMPTY", name="Empty")
        assert fam.get_copy_number("ARATH") == 0
        assert fam.get_species_count() == 0
        assert fam.get_total_genes() == 0
