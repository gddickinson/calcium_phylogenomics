"""
Genome Data Module
==================

Manage plant genome data and species information for phylogenomic analysis.
"""

import numpy as np
import pandas as pd
from dataclasses import dataclass, field
from typing import List, Dict, Optional, Set
from pathlib import Path
import json


@dataclass
class Species:
    """Data class for plant species."""
    
    species_id: str
    scientific_name: str
    common_name: Optional[str] = None
    
    # Taxonomy
    kingdom: str = "Plantae"
    phylum: Optional[str] = None
    clade: Optional[str] = None  # e.g., "Angiosperms", "Bryophytes"
    order: Optional[str] = None
    family: Optional[str] = None
    genus: Optional[str] = None
    
    # Genome info
    genome_size_mb: Optional[float] = None
    n_chromosomes: Optional[int] = None
    n_genes: Optional[int] = None
    
    # Traits
    traits: Dict[str, any] = field(default_factory=dict)
    
    # File paths
    proteome_file: Optional[str] = None
    genome_file: Optional[str] = None
    
    def has_trait(self, trait_name: str) -> bool:
        """Check if species has a trait."""
        return trait_name in self.traits
    
    def get_trait(self, trait_name: str, default=None):
        """Get trait value."""
        return self.traits.get(trait_name, default)


class TaxonomyHelper:
    """Helper for taxonomic classification."""
    
    # Major plant clades
    CLADES = {
        'Chlorophyta': ['Chlamydomonas', 'Volvox', 'Chlorella'],
        'Charophyta': ['Klebsormidium', 'Chara'],
        'Bryophytes': ['Marchantia', 'Physcomitrella', 'Sphagnum'],
        'Lycophytes': ['Selaginella', 'Isoetes'],
        'Monilophytes': ['Azolla', 'Ceratopteris'],  # Ferns
        'Gymnosperms': ['Picea', 'Pinus', 'Ginkgo'],
        'Basal_Angiosperms': ['Amborella', 'Nymphaea'],
        'Monocots': ['Oryza', 'Zea', 'Triticum', 'Brachypodium'],
        'Eudicots': ['Arabidopsis', 'Solanum', 'Glycine', 'Populus']
    }
    
    @staticmethod
    def infer_clade(genus: str) -> Optional[str]:
        """Infer clade from genus name."""
        for clade, genera in TaxonomyHelper.CLADES.items():
            if any(genus.startswith(g) for g in genera):
                return clade
        return None
    
    @staticmethod
    def is_land_plant(clade: str) -> bool:
        """Check if clade represents land plants."""
        land_clades = {'Bryophytes', 'Lycophytes', 'Monilophytes', 
                      'Gymnosperms', 'Basal_Angiosperms', 'Monocots', 'Eudicots'}
        return clade in land_clades
    
    @staticmethod
    def is_angiosperm(clade: str) -> bool:
        """Check if clade is angiosperm."""
        return clade in {'Basal_Angiosperms', 'Monocots', 'Eudicots'}


class GenomeDatabase:
    """Database of plant genomes."""
    
    def __init__(self):
        self.species: Dict[str, Species] = {}
    
    def add_species(self, species: Species):
        """Add species to database."""
        self.species[species.species_id] = species
    
    def get_species(self, species_id: str) -> Optional[Species]:
        """Get species by ID."""
        return self.species.get(species_id)
    
    def get_by_clade(self, clade: str) -> List[Species]:
        """Get all species in a clade."""
        return [s for s in self.species.values() if s.clade == clade]
    
    def get_by_trait(self, trait_name: str, trait_value=None) -> List[Species]:
        """Get species with specific trait."""
        if trait_value is None:
            return [s for s in self.species.values() if s.has_trait(trait_name)]
        else:
            return [s for s in self.species.values() 
                   if s.get_trait(trait_name) == trait_value]
    
    def to_dataframe(self) -> pd.DataFrame:
        """Convert to DataFrame."""
        data = []
        for species in self.species.values():
            data.append({
                'species_id': species.species_id,
                'scientific_name': species.scientific_name,
                'common_name': species.common_name,
                'clade': species.clade,
                'family': species.family,
                'n_genes': species.n_genes,
                'genome_size_mb': species.genome_size_mb
            })
        return pd.DataFrame(data)
    
    def load_from_csv(self, filepath: str):
        """Load species from CSV file."""
        df = pd.read_csv(filepath)
        
        for _, row in df.iterrows():
            species = Species(
                species_id=row['species_id'],
                scientific_name=row['scientific_name'],
                common_name=row.get('common_name'),
                clade=row.get('clade'),
                family=row.get('family'),
                genus=row.get('genus'),
                n_genes=row.get('n_genes'),
                genome_size_mb=row.get('genome_size_mb'),
                proteome_file=row.get('proteome_file')
            )
            self.add_species(species)
    
    def save_to_csv(self, filepath: str):
        """Save species to CSV."""
        df = self.to_dataframe()
        df.to_csv(filepath, index=False)
    
    def __len__(self):
        return len(self.species)
    
    def __iter__(self):
        return iter(self.species.values())


@dataclass
class GeneFamily:
    """Data class for gene family."""
    
    family_id: str
    name: str
    description: Optional[str] = None
    
    # Gene members (species_id -> gene_ids)
    members: Dict[str, List[str]] = field(default_factory=dict)
    
    # Functional annotation
    go_terms: List[str] = field(default_factory=list)
    pfam_domains: List[str] = field(default_factory=list)
    
    def add_gene(self, species_id: str, gene_id: str):
        """Add gene to family."""
        if species_id not in self.members:
            self.members[species_id] = []
        self.members[species_id].append(gene_id)
    
    def get_genes(self, species_id: str) -> List[str]:
        """Get genes for a species."""
        return self.members.get(species_id, [])
    
    def get_copy_number(self, species_id: str) -> int:
        """Get copy number in a species."""
        return len(self.members.get(species_id, []))
    
    def get_species_count(self) -> int:
        """Get number of species with this family."""
        return len(self.members)
    
    def get_total_genes(self) -> int:
        """Get total number of genes."""
        return sum(len(genes) for genes in self.members.values())


class Ca2SignalingGenes:
    """Curated list of Ca²⁺ signaling gene families."""
    
    # Ca2+ channels
    CHANNELS = {
        'GLR': 'Glutamate receptor-like channels',
        'CNGC': 'Cyclic nucleotide-gated channels',
        'TPC1': 'Two-pore channel 1',
        'Piezo': 'Mechanosensitive Piezo channels',
        'MCA': 'Mid1-complementing activity Ca2+ channels',
        'Annexin': 'Annexin channels',
        'OSC': 'Hyperosmolality-gated Ca2+ channels'
    }
    
    # Ca2+ pumps
    PUMPS = {
        'ACA': 'Auto-inhibited Ca2+-ATPase',
        'ECA': 'ER-type Ca2+-ATPase',
        'CAX': 'Cation exchanger'
    }
    
    # Ca2+ sensors
    SENSORS = {
        'CaM': 'Calmodulin',
        'CML': 'Calmodulin-like',
        'CPK': 'Ca2+-dependent protein kinase',
        'CBL': 'Calcineurin B-like',
        'CIPK': 'CBL-interacting protein kinase'
    }
    
    # Signaling molecules
    SIGNALING = {
        'PLC': 'Phospholipase C',
        'PI4K': 'Phosphatidylinositol 4-kinase',
        'PIP5K': 'Phosphatidylinositol-4-phosphate 5-kinase',
        'NPC': 'Non-specific phospholipase C'
    }
    
    @classmethod
    def get_all_families(cls) -> Dict[str, str]:
        """Get all Ca2+ signaling gene families."""
        all_families = {}
        all_families.update(cls.CHANNELS)
        all_families.update(cls.PUMPS)
        all_families.update(cls.SENSORS)
        all_families.update(cls.SIGNALING)
        return all_families
    
    @classmethod
    def get_family_category(cls, family_id: str) -> Optional[str]:
        """Get category for a family."""
        if family_id in cls.CHANNELS:
            return 'Channel'
        elif family_id in cls.PUMPS:
            return 'Pump'
        elif family_id in cls.SENSORS:
            return 'Sensor'
        elif family_id in cls.SIGNALING:
            return 'Signaling'
        return None


def create_example_database() -> GenomeDatabase:
    """Create example database with representative species."""
    db = GenomeDatabase()
    
    # Green algae (outgroup)
    chlamydomonas = Species(
        species_id="CHLRE",
        scientific_name="Chlamydomonas reinhardtii",
        common_name="Green alga",
        clade="Chlorophyta",
        genus="Chlamydomonas",
        n_genes=14500,
        genome_size_mb=111.0
    )
    chlamydomonas.traits = {
        'aquatic': True,
        'photosynthetic': True,
        'multicellular': False
    }
    
    # Bryophyte
    marchantia = Species(
        species_id="MARPO",
        scientific_name="Marchantia polymorpha",
        common_name="Liverwort",
        clade="Bryophytes",
        genus="Marchantia",
        n_genes=19000,
        genome_size_mb=226.0
    )
    marchantia.traits = {
        'land_plant': True,
        'vascular': False,
        'stomata': False
    }
    
    # Lycophyte
    selaginella = Species(
        species_id="SELMO",
        scientific_name="Selaginella moellendorffii",
        common_name="Spike moss",
        clade="Lycophytes",
        genus="Selaginella",
        n_genes=22300,
        genome_size_mb=212.0
    )
    selaginella.traits = {
        'land_plant': True,
        'vascular': True,
        'stomata': True
    }
    
    # Gymnosperm
    picea = Species(
        species_id="PICAB",
        scientific_name="Picea abies",
        common_name="Norway spruce",
        clade="Gymnosperms",
        genus="Picea",
        n_genes=28300,
        genome_size_mb=19600.0
    )
    picea.traits = {
        'land_plant': True,
        'vascular': True,
        'seed_plant': True,
        'drought_tolerant': True
    }
    
    # Basal angiosperm
    amborella = Species(
        species_id="AMBTR",
        scientific_name="Amborella trichopoda",
        common_name="Amborella",
        clade="Basal_Angiosperms",
        genus="Amborella",
        n_genes=26800,
        genome_size_mb=706.0
    )
    amborella.traits = {
        'land_plant': True,
        'angiosperm': True,
        'basal': True
    }
    
    # Monocot - rice
    oryza = Species(
        species_id="ORYSA",
        scientific_name="Oryza sativa",
        common_name="Rice",
        clade="Monocots",
        family="Poaceae",
        genus="Oryza",
        n_genes=37500,
        genome_size_mb=389.0
    )
    oryza.traits = {
        'land_plant': True,
        'angiosperm': True,
        'crop': True,
        'salt_tolerant': True
    }
    
    # Eudicot - Arabidopsis
    arabidopsis = Species(
        species_id="ARATH",
        scientific_name="Arabidopsis thaliana",
        common_name="Thale cress",
        clade="Eudicots",
        family="Brassicaceae",
        genus="Arabidopsis",
        n_genes=27400,
        genome_size_mb=135.0
    )
    arabidopsis.traits = {
        'land_plant': True,
        'angiosperm': True,
        'model_organism': True
    }
    
    # Add all to database
    for species in [chlamydomonas, marchantia, selaginella, picea, 
                    amborella, oryza, arabidopsis]:
        db.add_species(species)
    
    return db


if __name__ == "__main__":
    # Test code
    print("Testing Genome Data Module\n")
    
    # Test 1: Create example database
    print("Test 1: Example Database")
    db = create_example_database()
    print(f"  Created database with {len(db)} species")
    
    df = db.to_dataframe()
    print("\n  Species:")
    print(df[['species_id', 'scientific_name', 'clade', 'n_genes']])
    
    # Test 2: Query by clade
    print("\nTest 2: Query by Clade")
    angiosperms = db.get_by_clade('Monocots')
    print(f"  Monocots: {len(angiosperms)}")
    for s in angiosperms:
        print(f"    - {s.scientific_name}")
    
    # Test 3: Taxonomy helper
    print("\nTest 3: Taxonomy Helper")
    helper = TaxonomyHelper()
    
    for species in db:
        is_land = helper.is_land_plant(species.clade)
        is_angio = helper.is_angiosperm(species.clade)
        print(f"  {species.scientific_name}: Land={is_land}, Angiosperm={is_angio}")
    
    # Test 4: Ca2+ signaling families
    print("\nTest 4: Ca²⁺ Signaling Families")
    families = Ca2SignalingGenes.get_all_families()
    print(f"  Total families: {len(families)}")
    
    for fam_id, description in list(families.items())[:5]:
        category = Ca2SignalingGenes.get_family_category(fam_id)
        print(f"    {fam_id} ({category}): {description}")
    
    # Test 5: Gene family
    print("\nTest 5: Gene Family Example")
    cpk_family = GeneFamily(
        family_id="CPK",
        name="Calcium-dependent protein kinase",
        description="CPK family sensors"
    )
    
    cpk_family.add_gene("ARATH", "AT1G05410")
    cpk_family.add_gene("ARATH", "AT1G18890")
    cpk_family.add_gene("ORYSA", "LOC_Os01g55450")
    
    print(f"  Family: {cpk_family.name}")
    print(f"  Species: {cpk_family.get_species_count()}")
    print(f"  Total genes: {cpk_family.get_total_genes()}")
    print(f"  Arabidopsis copies: {cpk_family.get_copy_number('ARATH')}")
    
    print("\nTest complete!")
