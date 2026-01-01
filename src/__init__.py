"""
Calcium Phylogenomics
=====================

Phylogenomic analysis of Ca²⁺ signaling evolution across 1000+ plant genomes.

Modules:
--------
- genome_data: Genome and species data management
- orthology: Ortholog detection and gene family clustering
- phylogenetics: Phylogenetic tree construction and analysis
- gene_family_evolution: Gene family expansion/contraction analysis
- trait_analysis: Correlation with plant traits
- network_analysis: Ca²⁺ signaling network evolution
- visualization: Plotting and visualization tools
- utils: Utility functions

Author: George (2025)
License: MIT
"""

__version__ = "1.0.0"
__author__ = "George"

from . import genome_data
from . import orthology
from . import phylogenetics
from . import gene_family_evolution
from . import trait_analysis
from . import network_analysis
from . import visualization
from . import utils

__all__ = [
    'genome_data',
    'orthology',
    'phylogenetics',
    'gene_family_evolution',
    'trait_analysis',
    'network_analysis',
    'visualization',
    'utils'
]
