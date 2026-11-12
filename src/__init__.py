"""
Calcium Phylogenomics
=====================

Phylogenomic analysis of Ca2+ signaling evolution across 1000+ plant genomes.

Modules:
--------
- genome_data: Genome and species data management
- orthology: Ortholog detection and gene family clustering
- gene_family_evolution: Gene family expansion/contraction analysis
- visualization: Plotting and visualization tools
- gui_app: Tabbed GUI interface
- example_data: the illustrative demo values (not results) shared by GUI, examples and web

Author: George (2025)
License: MIT
"""

__version__ = "1.0.0"
__author__ = "George"

from . import genome_data
from . import orthology
from . import gene_family_evolution
from . import visualization
from . import gui_app
from . import example_data

__all__ = [
    'genome_data',
    'orthology',
    'gene_family_evolution',
    'visualization',
    'gui_app',
    'example_data',
]
