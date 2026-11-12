"""
Example Data Module
===================

The small ILLUSTRATIVE dataset the toolkit's demos use (GUI demo mode, examples/example_workflow.py and the web
interface). These are hand-typed example values chosen to exercise the analyses; they are NOT results of any
genome analysis and must not be cited as findings. Gathered here so every demo uses the same numbers.

Contents
--------
- EXAMPLE_COPY_NUMBERS: family -> {species_id: copy number} (CPK for 7 species, CBL for 4 species)
- EXAMPLE_ANCESTRAL_COUNT: ancestral copy number assumed in the CPK demo (the Chlamydomonas count)
- EXAMPLE_BRANCH_LENGTHS: species_id -> approximate branch length used by the birth-death demo
- EXAMPLE_DROUGHT_SCORES: species_id -> illustrative drought-tolerance score (an ordinal 1-8 example scale)
- EXAMPLE_ENRICHMENT: expanded families, all families and categories used by the enrichment demo
- example_counts(family_id): copy numbers for a family, or None when the example has none
"""

from typing import Dict, Optional

ILLUSTRATIVE_NOTE = "Illustrative example values, not results."

EXAMPLE_COPY_NUMBERS: Dict[str, Dict[str, int]] = {
    'CPK': {
        'CHLRE': 2,   # Chlamydomonas (green alga)
        'MARPO': 15,  # Marchantia (liverwort)
        'SELMO': 18,  # Selaginella (lycophyte)
        'PICAB': 25,  # Picea (Norway spruce)
        'AMBTR': 28,  # Amborella (basal angiosperm)
        'ORYSA': 31,  # Oryza (rice)
        'ARATH': 34,  # Arabidopsis
    },
    # The GUI's example CBL orthogroup (OG0000002): no gene in Chlamydomonas.
    'CBL': {
        'CHLRE': 0,
        'MARPO': 5,
        'ARATH': 10,
        'ORYSA': 10,
    },
}

EXAMPLE_ANCESTRAL_COUNT = 2

EXAMPLE_BRANCH_LENGTHS: Dict[str, float] = {
    'CHLRE': 1.0,
    'MARPO': 0.8,
    'SELMO': 0.6,
    'PICAB': 0.4,
    'AMBTR': 0.3,
    'ORYSA': 0.25,
    'ARATH': 0.25,
}

EXAMPLE_DROUGHT_SCORES: Dict[str, int] = {
    'CHLRE': 1,
    'MARPO': 3,
    'SELMO': 5,
    'PICAB': 8,
    'AMBTR': 6,
    'ORYSA': 7,
    'ARATH': 6,
}

EXAMPLE_ENRICHMENT = {
    'expanded': ['CPK', 'CBL', 'CIPK', 'CML'],
    'all_families': ['CPK', 'CBL', 'CIPK', 'CML', 'GLR', 'CNGC', 'ACA', 'ECA'],
    'categories': {
        'Ca2+_sensor': ['CPK', 'CBL', 'CML'],
        'Ca2+_channel': ['GLR', 'CNGC'],
        'Ca2+_pump': ['ACA', 'ECA'],
    },
}


def example_counts(family_id: str) -> Optional[Dict[str, int]]:
    """Example copy numbers for a family (a copy), or None if the example data has none."""
    counts = EXAMPLE_COPY_NUMBERS.get(family_id)
    return dict(counts) if counts is not None else None
