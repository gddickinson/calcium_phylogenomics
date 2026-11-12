"""
Gene Family Evolution Module
=============================

Analyze gene family expansion/contraction across phylogeny.
"""

import numpy as np
import pandas as pd
from dataclasses import dataclass
from typing import List, Dict, Optional, Tuple
from scipy import stats


@dataclass
class GeneFamilyProfile:
    """Gene family evolutionary profile."""
    
    family_id: str
    family_name: str
    
    # Copy numbers across species
    copy_numbers: Dict[str, int]
    
    # Evolutionary events
    expansions: List[Tuple[str, int]] = None  # (species, change)
    contractions: List[Tuple[str, int]] = None
    
    # Statistics
    mean_copy_number: Optional[float] = None
    variance: Optional[float] = None
    
    def __post_init__(self):
        """Calculate statistics."""
        counts = list(self.copy_numbers.values())
        self.mean_copy_number = np.mean(counts) if counts else 0.0
        self.variance = np.var(counts) if counts else 0.0
        
        if self.expansions is None:
            self.expansions = []
        if self.contractions is None:
            self.contractions = []
    
    def get_max_copy_number(self) -> Tuple[str, int]:
        """Get species with maximum copy number."""
        if not self.copy_numbers:
            return (None, 0)
        max_species = max(self.copy_numbers.items(), key=lambda x: x[1])
        return max_species
    
    def get_expansion_score(self) -> float:
        """Calculate expansion score (max / mean)."""
        if self.mean_copy_number == 0:
            return 0.0
        max_copies = max(self.copy_numbers.values()) if self.copy_numbers else 0
        return max_copies / self.mean_copy_number


class ExpansionContractionAnalyzer:
    """Analyze gene family expansions and contractions."""
    
    @staticmethod
    def detect_expansions(gene_counts: Dict[str, int],
                         ancestral_count: int = 1,
                         fold_change_threshold: float = 2.0) -> List[Tuple[str, int]]:
        """
        Detect expanded gene families.
        
        Parameters
        ----------
        gene_counts : Dict[str, int]
            Copy numbers per species
        ancestral_count : int
            Estimated ancestral copy number
        fold_change_threshold : float
            Minimum fold-change for expansion
            
        Returns
        -------
        expansions : List[Tuple[str, int]]
            (species, copies) for expanded families
        """
        expansions = []
        threshold_count = ancestral_count * fold_change_threshold
        
        for species, count in gene_counts.items():
            if count >= threshold_count:
                expansions.append((species, count))
        
        return expansions
    
    @staticmethod
    def detect_contractions(gene_counts: Dict[str, int],
                           ancestral_count: int = 1) -> List[Tuple[str, int]]:
        """
        Detect contracted gene families (losses).
        
        Returns species with count < ancestral count.
        """
        contractions = []
        
        for species, count in gene_counts.items():
            if count < ancestral_count:
                contractions.append((species, count))
        
        return contractions
    
    @staticmethod
    def calculate_expansion_rate(gene_counts: Dict[str, int],
                                 divergence_times: Dict[str, float],
                                 ancestral_count: int = 1) -> Dict[str, float]:
        """
        Calculate expansion rate (genes/MY).
        
        Parameters
        ----------
        gene_counts : Dict[str, int]
            Current copy numbers
        divergence_times : Dict[str, float]
            Time since divergence (million years)
        ancestral_count : int
            Ancestral copy number
            
        Returns
        -------
        rates : Dict[str, float]
            Expansion rate per species (genes/MY)
        """
        rates = {}
        
        for species, count in gene_counts.items():
            if species in divergence_times and divergence_times[species] > 0:
                delta_genes = count - ancestral_count
                time = divergence_times[species]
                rates[species] = delta_genes / time
        
        return rates


class CladSpecificAnalyzer:
    """Analyze clade-specific patterns."""
    
    @staticmethod
    def identify_clade_specific_families(gene_counts: Dict[str, int],
                                         species_to_clade: Dict[str, str],
                                         min_presence: float = 0.8) -> Dict[str, List[str]]:
        """
        Identify families specific to certain clades.
        
        Parameters
        ----------
        gene_counts : Dict[str, int]
            Copy numbers per species
        species_to_clade : Dict[str, str]
            Mapping of species to clades
        min_presence : float
            Minimum presence fraction within clade
            
        Returns
        -------
        clade_specific : Dict[str, List[str]]
            Clades with their specific families
        """
        # Group species by clade
        clade_species = {}
        for species, clade in species_to_clade.items():
            if clade not in clade_species:
                clade_species[clade] = []
            clade_species[clade].append(species)
        
        # Check each clade
        clade_specific = {}
        
        for clade, species_list in clade_species.items():
            # Count presence in this clade
            present_in_clade = sum(1 for sp in species_list 
                                  if gene_counts.get(sp, 0) > 0)
            presence_fraction = present_in_clade / len(species_list)
            
            # Count presence outside clade
            other_species = [sp for sp in gene_counts.keys() 
                           if sp not in species_list]
            present_outside = sum(1 for sp in other_species
                                if gene_counts.get(sp, 0) > 0)
            
            # Specific if high presence in clade, low outside
            if presence_fraction >= min_presence and present_outside == 0:
                if clade not in clade_specific:
                    clade_specific[clade] = []
                clade_specific[clade].append(f"Family specific to {clade}")
        
        return clade_specific
    
    @staticmethod
    def test_clade_expansion(gene_counts: Dict[str, int],
                            species_to_clade: Dict[str, str],
                            test_clade: str) -> Dict:
        """
        Test if gene family is expanded in a specific clade.
        
        Uses Mann-Whitney U test to compare copy numbers.
        
        Returns
        -------
        result : Dict
            Statistical test results
        """
        # Split into test clade vs others
        in_clade = []
        out_clade = []
        
        for species, count in gene_counts.items():
            clade = species_to_clade.get(species)
            if clade == test_clade:
                in_clade.append(count)
            elif clade:
                out_clade.append(count)
        
        if len(in_clade) < 2 or len(out_clade) < 2:
            return {
                'test': 'Mann-Whitney U',
                'clade': test_clade,
                'p_value': None,
                'significant': False,
                'mean_in_clade': np.mean(in_clade) if in_clade else 0,
                'mean_out_clade': np.mean(out_clade) if out_clade else 0
            }
        
        # Perform test
        statistic, p_value = stats.mannwhitneyu(in_clade, out_clade, 
                                               alternative='greater')
        
        return {
            'test': 'Mann-Whitney U',
            'clade': test_clade,
            'statistic': statistic,
            'p_value': p_value,
            'significant': p_value < 0.05,
            'mean_in_clade': np.mean(in_clade),
            'mean_out_clade': np.mean(out_clade),
            'fold_change': np.mean(in_clade) / np.mean(out_clade) if np.mean(out_clade) > 0 else float('inf')
        }


class FunctionalEnrichmentAnalyzer:
    """Analyze functional enrichment in expanded families."""
    
    @staticmethod
    def test_enrichment(expanded_families: List[str],
                       all_families: List[str],
                       functional_categories: Dict[str, List[str]]) -> pd.DataFrame:
        """
        Test for enrichment of functional categories in expanded families.
        
        Uses Fisher's exact test.
        
        Parameters
        ----------
        expanded_families : List[str]
            List of expanded family IDs
        all_families : List[str]
            List of all family IDs
        functional_categories : Dict[str, List[str]]
            Category -> list of family IDs
            
        Returns
        -------
        results : pd.DataFrame
            Enrichment test results
        """
        results = []
        
        # The 2x2 tables are built within the universe of all_families: category or expanded
        # families outside it would otherwise give negative or wrong cells.
        universe = set(all_families)
        expanded = set(expanded_families) & universe
        n_expanded = len(expanded)
        n_total = len(universe)
        
        for category, category_families in functional_categories.items():
            category_families = set(category_families) & universe
            # 2x2 contingency table
            in_cat_expanded = len(expanded & category_families)
            in_cat_not_expanded = len(category_families - expanded)
            not_cat_expanded = n_expanded - in_cat_expanded
            not_cat_not_expanded = n_total - n_expanded - in_cat_not_expanded
            
            # Fisher's exact test
            table = [
                [in_cat_expanded, in_cat_not_expanded],
                [not_cat_expanded, not_cat_not_expanded]
            ]
            
            oddsratio, p_value = stats.fisher_exact(table, alternative='greater')
            
            results.append({
                'category': category,
                'n_expanded': in_cat_expanded,
                'n_category': len(category_families),  # within all_families
                'odds_ratio': oddsratio,
                'p_value': p_value,
                'enriched': p_value < 0.05
            })
        
        return pd.DataFrame(results).sort_values('p_value')


class EvolutionaryRateAnalyzer:
    """Analyze evolutionary rates of gene families."""
    
    @staticmethod
    def calculate_birth_death_rates(copy_numbers: Dict[str, int],
                                    branch_lengths: Dict[str, float],
                                    ancestral_count: int = 1) -> Dict:
        """
        Estimate birth-death rates.
        
        Simple model: assumes births and deaths occur at constant rates.
        
        Parameters
        ----------
        copy_numbers : Dict[str, int]
            Current copy numbers
        branch_lengths : Dict[str, float]
            Branch lengths (substitutions/site or time)
        ancestral_count : int
            Ancestral copy number
            
        Returns
        -------
        rates : Dict
            Birth and death rate estimates
        """
        total_change = 0
        total_time = 0
        # Only species with a branch length are measured (for the change and for the birth/death split).
        measured = {sp: c for sp, c in copy_numbers.items() if sp in branch_lengths}
        
        for species, count in measured.items():
            change = abs(count - ancestral_count)
            total_change += change
            total_time += branch_lengths[species]
        
        if total_time == 0:
            return {'birth_rate': 0, 'death_rate': 0, 'net_rate': 0,
                    'total_change': total_change, 'total_time': total_time}
        
        # Simple estimate: rate = total change / total time
        rate = total_change / total_time
        
        # Partition into birth and death (simplified)
        expansions = sum(1 for c in measured.values() if c > ancestral_count)
        contractions = sum(1 for c in measured.values() if c < ancestral_count)
        
        total_events = expansions + contractions
        if total_events > 0:
            birth_fraction = expansions / total_events
            birth_rate = rate * birth_fraction
            death_rate = rate * (1 - birth_fraction)
        else:
            birth_rate = 0
            death_rate = 0
        
        return {
            'birth_rate': birth_rate,
            'death_rate': death_rate,
            'net_rate': birth_rate - death_rate,
            'total_change': total_change,
            'total_time': total_time
        }


if __name__ == "__main__":
    # Test code
    print("Testing Gene Family Evolution Module\n")
    
    # Test 1: Gene family profile
    print("Test 1: Gene Family Profile")
    
    cpk_counts = {
        'CHLRE': 2,
        'MARPO': 15,
        'ARATH': 34,
        'ORYSA': 31
    }
    
    profile = GeneFamilyProfile(
        family_id="CPK",
        family_name="Calcium-dependent protein kinase",
        copy_numbers=cpk_counts
    )
    
    print(f"  Family: {profile.family_name}")
    print(f"  Mean copies: {profile.mean_copy_number:.1f}")
    print(f"  Variance: {profile.variance:.1f}")
    
    max_species, max_count = profile.get_max_copy_number()
    print(f"  Max: {max_species} with {max_count} copies")
    print(f"  Expansion score: {profile.get_expansion_score():.2f}")
    
    # Test 2: Expansion detection
    print("\nTest 2: Expansion Detection")
    
    analyzer = ExpansionContractionAnalyzer()
    expansions = analyzer.detect_expansions(cpk_counts, ancestral_count=2)
    
    print(f"  Expanded in {len(expansions)} species:")
    for species, count in expansions:
        print(f"    {species}: {count} copies")
    
    # Test 3: Clade-specific analysis
    print("\nTest 3: Clade-Specific Analysis")
    
    species_to_clade = {
        'CHLRE': 'Chlorophyta',
        'MARPO': 'Bryophytes',
        'ARATH': 'Eudicots',
        'ORYSA': 'Monocots'
    }
    
    clade_analyzer = CladSpecificAnalyzer()
    test_result = clade_analyzer.test_clade_expansion(
        cpk_counts,
        species_to_clade,
        'Eudicots'
    )
    
    print(f"  Testing expansion in: {test_result['clade']}")
    print(f"  Mean in clade: {test_result['mean_in_clade']:.1f}")
    print(f"  Mean outside: {test_result['mean_out_clade']:.1f}")
    if test_result['p_value']:
        print(f"  P-value: {test_result['p_value']:.4f}")
        print(f"  Significant: {test_result['significant']}")
    
    # Test 4: Functional enrichment
    print("\nTest 4: Functional Enrichment")
    
    expanded = ['CPK', 'CBL', 'CIPK', 'CML']
    all_families = ['CPK', 'CBL', 'CIPK', 'CML', 'GLR', 'CNGC', 'ACA', 'ECA']
    
    categories = {
        'Ca2+_sensor': ['CPK', 'CBL', 'CML'],
        'Ca2+_channel': ['GLR', 'CNGC'],
        'Ca2+_pump': ['ACA', 'ECA']
    }
    
    enrichment_analyzer = FunctionalEnrichmentAnalyzer()
    enrichment = enrichment_analyzer.test_enrichment(expanded, all_families, categories)
    
    print("  Enrichment results:")
    print(enrichment[['category', 'n_expanded', 'n_category', 'p_value', 'enriched']])
    
    # Test 5: Birth-death rates
    print("\nTest 5: Evolutionary Rates")
    
    branch_lengths = {
        'CHLRE': 1.0,
        'MARPO': 0.8,
        'ARATH': 0.3,
        'ORYSA': 0.3
    }
    
    rate_analyzer = EvolutionaryRateAnalyzer()
    rates = rate_analyzer.calculate_birth_death_rates(
        cpk_counts, branch_lengths, ancestral_count=2
    )
    
    print(f"  Birth rate: {rates['birth_rate']:.2f} genes/unit")
    print(f"  Death rate: {rates['death_rate']:.2f} genes/unit")
    print(f"  Net rate: {rates['net_rate']:.2f} genes/unit")
    
    print("\nTest complete!")
