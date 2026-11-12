#!/usr/bin/env python3
"""
Example Workflow: Analyzing CPK Family Evolution

This script demonstrates the complete workflow for analyzing
calcium-dependent protein kinase (CPK) evolution across plants.

All copy numbers, branch lengths and drought scores are the ILLUSTRATIVE example
values in src/example_data.py, not results; the printed summary only shows what
the analyses report on them.
"""

import sys
from pathlib import Path

# Add src to path
sys.path.insert(0, str(Path(__file__).parent.parent / 'src'))

from genome_data import create_example_database, Ca2SignalingGenes
from orthology import OrthologGroup, OrthologyDatabase
from gene_family_evolution import (GeneFamilyProfile, 
                                   ExpansionContractionAnalyzer,
                                   CladSpecificAnalyzer)
from visualization import GeneFamilyPlotter, TraitCorrelationPlotter
from example_data import (EXAMPLE_ANCESTRAL_COUNT, EXAMPLE_BRANCH_LENGTHS,
                          EXAMPLE_DROUGHT_SCORES, example_counts)
import pandas as pd
import numpy as np


def main():
    print("=" * 80)
    print("CPK FAMILY EVOLUTION ANALYSIS")
    print("=" * 80)
    
    # Step 1: Load genome database
    print("\n[Step 1] Loading Genome Database")
    print("-" * 80)
    
    db = create_example_database()
    print(f"✓ Loaded {len(db)} species")
    
    # Show species
    df = db.to_dataframe()
    print("\nSpecies:")
    print(df[['species_id', 'scientific_name', 'clade']])
    
    # Step 2: Define CPK family copy numbers
    print("\n[Step 2] CPK Gene Family Profiling")
    print("-" * 80)
    
    cpk_counts = example_counts('CPK')  # illustrative example values
    
    profile = GeneFamilyProfile(
        family_id="CPK",
        family_name="Calcium-dependent protein kinase",
        copy_numbers=cpk_counts
    )
    
    print(f"✓ CPK Family Profile:")
    print(f"  Mean copy number: {profile.mean_copy_number:.1f}")
    print(f"  Variance: {profile.variance:.1f}")
    
    max_species, max_count = profile.get_max_copy_number()
    print(f"  Maximum: {max_species} with {max_count} copies")
    print(f"  Expansion score: {profile.get_expansion_score():.2f}")
    
    # Step 3: Detect expansions
    print("\n[Step 3] Expansion Detection")
    print("-" * 80)
    
    analyzer = ExpansionContractionAnalyzer()
    
    # Detect expansions (>2× ancestral count)
    expansions = analyzer.detect_expansions(
        cpk_counts,
        ancestral_count=EXAMPLE_ANCESTRAL_COUNT,  # the Chlamydomonas count in the example
        fold_change_threshold=2.0
    )
    
    print(f"✓ Detected {len(expansions)} expanded lineages:")
    for species, count in sorted(expansions, key=lambda x: x[1]):
        fold_change = count / 2
        print(f"  {species}: {count} copies ({fold_change:.1f}× expansion)")
    
    # Step 4: Clade-specific analysis
    print("\n[Step 4] Clade-Specific Patterns")
    print("-" * 80)
    
    species_to_clade = {
        'CHLRE': 'Chlorophyta',
        'MARPO': 'Bryophytes',
        'SELMO': 'Lycophytes',
        'PICAB': 'Gymnosperms',
        'AMBTR': 'Basal_Angiosperms',
        'ORYSA': 'Monocots',
        'ARATH': 'Eudicots'
    }
    
    clade_analyzer = CladSpecificAnalyzer()
    
    # Test expansion in angiosperms
    angiosperm_test = clade_analyzer.test_clade_expansion(
        cpk_counts,
        species_to_clade,
        'Eudicots'
    )
    
    print("✓ Eudicot Expansion Test:")
    print(f"  Mean in Eudicots: {angiosperm_test['mean_in_clade']:.1f}")
    print(f"  Mean outside: {angiosperm_test['mean_out_clade']:.1f}")
    if angiosperm_test['p_value']:
        print(f"  P-value: {angiosperm_test['p_value']:.4f}")
        print(f"  Significant: {angiosperm_test['significant']}")
        print(f"  Fold-change: {angiosperm_test['fold_change']:.2f}×")
    
    # Test land plant expansion
    land_plants = ['MARPO', 'SELMO', 'PICAB', 'AMBTR', 'ORYSA', 'ARATH']
    land_counts = [cpk_counts[sp] for sp in land_plants]
    algae_count = cpk_counts['CHLRE']
    
    print("\n✓ Land Plant vs Algae:")
    print(f"  Land plants: {np.mean(land_counts):.1f} ± {np.std(land_counts):.1f} copies")
    print(f"  Algae: {algae_count} copies")
    print(f"  Expansion: {np.mean(land_counts) / algae_count:.1f}× at land colonization")
    
    # Step 5: Evolutionary rates
    print("\n[Step 5] Evolutionary Rates")
    print("-" * 80)
    
    # Branch lengths (approximate, in substitutions per site)
    branch_lengths = EXAMPLE_BRANCH_LENGTHS
    
    from gene_family_evolution import EvolutionaryRateAnalyzer
    rate_analyzer = EvolutionaryRateAnalyzer()
    
    rates = rate_analyzer.calculate_birth_death_rates(
        cpk_counts,
        branch_lengths,
        ancestral_count=2
    )
    
    print("✓ Birth-Death Model:")
    print(f"  Birth rate: {rates['birth_rate']:.3f} genes/substitution")
    print(f"  Death rate: {rates['death_rate']:.3f} genes/substitution")
    print(f"  Net rate: {rates['net_rate']:.3f} genes/substitution")
    print(f"  Total change: {rates['total_change']} genes")
    
    # Step 6: Trait correlation
    print("\n[Step 6] Trait Correlation Analysis")
    print("-" * 80)
    
    # Example: CPK count vs drought tolerance
    # (illustrative hypothesis: more CPKs, better stress response)
    drought_scores = EXAMPLE_DROUGHT_SCORES  # illustrative scores
    
    gene_counts_list = [cpk_counts[sp] for sp in drought_scores.keys()]
    drought_list = list(drought_scores.values())
    
    from scipy.stats import pearsonr
    r, p_val = pearsonr(gene_counts_list, drought_list)
    
    print("✓ CPK Count vs Drought Tolerance:")
    print(f"  Correlation (r): {r:.3f}")
    print(f"  P-value: {p_val:.4f}")
    print(f"  Significant: {p_val < 0.05}")
    
    # Step 7: Visualization
    print("\n[Step 7] Generating Visualizations")
    print("-" * 80)
    
    output_dir = Path(__file__).parent.parent / "results"
    output_dir.mkdir(exist_ok=True)
    
    # Plot trait correlation
    TraitCorrelationPlotter.plot_trait_correlation(
        gene_counts_list,
        drought_list,
        "Drought Tolerance Score",
        output_path=str(output_dir / "cpk_drought_correlation.png")
    )
    print("✓ Saved: cpk_drought_correlation.png")
    
    # Summary
    print("\n" + "=" * 80)
    print("SUMMARY OF THE ILLUSTRATIVE EXAMPLE (example values, not results)")
    print("=" * 80)
    print(f"""
CPK Family Evolution:

Ancestral State (Chlorophyta): 2 copies
Land Plant Expansion: {np.mean(land_counts)/2:.1f}× increase
Peak Diversity (Eudicots): {max_count} copies

What the analyses report on these example values:
1. Expansion relative to the ancestral count in land plants
2. Higher counts in the angiosperms of the example
3. Correlation with the example drought scores (r={r:.2f})
4. Birth rate {rates['birth_rate']:.3f} genes/unit

Hypothesis this toolkit is built to test on real genomes:
CPKs expanded as plants colonized land, possibly facilitating
adaptation to terrestrial stresses (drought, temperature,
pathogens). These example numbers are not evidence for it.

Next Steps:
1. Extend to 1000+ genomes for comprehensive analysis
2. Test additional trait correlations
3. Analyze other Ca²⁺ signaling families
4. Build integrated network models
""")
    
    print("\nAnalysis complete! Check results/ directory for outputs.")


if __name__ == "__main__":
    main()
