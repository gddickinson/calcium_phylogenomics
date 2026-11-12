"""
Visualization Module
====================

Plotting tools for phylogenomic analysis.
"""

import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd
from typing import List, Dict, Optional, Tuple
from pathlib import Path


class PhylogeneticTreePlotter:
    """Plot phylogenetic trees."""
    
    @staticmethod
    def plot_simple_tree(species_list: List[str],
                        output_path: Optional[str] = None):
        """
        Plot simple species tree.
        
        This is a placeholder. For real trees, use ete3 or Bio.Phylo.
        """
        fig, ax = plt.subplots(figsize=(10, 8))
        
        n_species = len(species_list)
        y_pos = np.arange(n_species)
        
        # Simple dendrogram-like visualization
        for i, species in enumerate(species_list):
            ax.text(0, i, species, va='center', fontsize=10)
            ax.plot([0.5, 1], [i, i], 'k-', linewidth=2)
        
        ax.set_xlim(-0.5, 1.5)
        ax.set_ylim(-1, n_species)
        ax.axis('off')
        ax.set_title('Species Tree', fontsize=14, fontweight='bold')
        
        if output_path:
            plt.savefig(output_path, dpi=150, bbox_inches='tight')
            plt.close()
        else:
            plt.show()


class GeneFamilyPlotter:
    """Plot gene family evolution."""
    
    @staticmethod
    def plot_copy_number_heatmap(count_matrix: pd.DataFrame,
                                 output_path: Optional[str] = None,
                                 title: str = "Gene Copy Numbers"):
        """
        Plot heatmap of gene copy numbers.
        
        Parameters
        ----------
        count_matrix : pd.DataFrame
            Rows = families, Columns = species
        output_path : Optional[str]
            Save path
        title : str
            Plot title
        """
        fig, ax = plt.subplots(figsize=(12, 10))
        
        sns.heatmap(count_matrix, cmap='YlOrRd', annot=False,
                   cbar_kws={'label': 'Copy Number'},
                   ax=ax)
        
        ax.set_xlabel('Species', fontsize=12, fontweight='bold')
        ax.set_ylabel('Gene Family', fontsize=12, fontweight='bold')
        ax.set_title(title, fontsize=14, fontweight='bold')
        
        plt.xticks(rotation=45, ha='right')
        plt.yticks(rotation=0)
        plt.tight_layout()
        
        if output_path:
            plt.savefig(output_path, dpi=150, bbox_inches='tight')
            plt.close()
        else:
            plt.show()
    
    @staticmethod
    def plot_family_size_distribution(family_sizes: List[int],
                                      output_path: Optional[str] = None,
                                      ax=None):
        """Plot distribution of gene family sizes (on `ax` if given, e.g. a GUI-embedded figure)."""
        embedded = ax is not None
        if not embedded:
            fig, ax = plt.subplots(figsize=(10, 6))
        
        ax.hist(family_sizes, bins=30, color='steelblue', 
               edgecolor='black', alpha=0.7)
        
        ax.set_xlabel('Family Size (# genes)', fontsize=12, fontweight='bold')
        ax.set_ylabel('Number of Families', fontsize=12, fontweight='bold')
        ax.set_title('Gene Family Size Distribution', fontsize=14, fontweight='bold')
        ax.grid(True, alpha=0.3)
        
        # Add median line
        median = np.median(family_sizes)
        ax.axvline(median, color='red', linestyle='--', linewidth=2,
                  label=f'Median: {median:.0f}')
        ax.legend()
        
        if embedded:
            return ax
        if output_path:
            plt.savefig(output_path, dpi=150, bbox_inches='tight')
            plt.close()
        else:
            plt.show()
    
    @staticmethod
    def plot_expansion_comparison(expansion_data: pd.DataFrame,
                                  output_path: Optional[str] = None):
        """
        Compare gene family expansions across clades.
        
        Parameters
        ----------
        expansion_data : pd.DataFrame
            Columns: 'clade', 'family', 'fold_change'
        """
        fig, ax = plt.subplots(figsize=(12, 8))
        
        # Group by clade
        clades = expansion_data['clade'].unique()
        
        for i, clade in enumerate(clades):
            clade_data = expansion_data[expansion_data['clade'] == clade]
            x = np.arange(len(clade_data))
            ax.bar(x + i*0.2, clade_data['fold_change'], width=0.2,
                  label=clade, alpha=0.7)
        
        ax.set_xlabel('Gene Family', fontsize=12, fontweight='bold')
        ax.set_ylabel('Fold Change', fontsize=12, fontweight='bold')
        ax.set_title('Gene Family Expansions by Clade', fontsize=14, fontweight='bold')
        ax.axhline(1, color='black', linestyle='--', linewidth=1, alpha=0.5)
        ax.legend()
        ax.grid(True, alpha=0.3, axis='y')
        
        if output_path:
            plt.savefig(output_path, dpi=150, bbox_inches='tight')
            plt.close()
        else:
            plt.show()


class PresenceAbsencePlotter:
    """Plot presence/absence patterns."""
    
    @staticmethod
    def plot_presence_absence(pa_matrix: pd.DataFrame,
                             output_path: Optional[str] = None,
                             title: str = "Gene Family Presence/Absence",
                             ax=None):
        """
        Plot presence/absence matrix.
        
        Parameters
        ----------
        pa_matrix : pd.DataFrame
            Binary matrix (1=present, 0=absent)
        ax : optional matplotlib Axes to draw on (e.g. a GUI-embedded figure); then nothing is shown or saved
        """
        embedded = ax is not None
        if not embedded:
            fig, ax = plt.subplots(figsize=(12, 10))
        
        sns.heatmap(pa_matrix, cmap='RdYlGn', vmin=0, vmax=1,
                   cbar_kws={'label': 'Present (1) / Absent (0)'},
                   ax=ax)
        
        ax.set_xlabel('Species', fontsize=12, fontweight='bold')
        ax.set_ylabel('Gene Family', fontsize=12, fontweight='bold')
        ax.set_title(title, fontsize=14, fontweight='bold')
        
        if embedded:
            ax.tick_params(axis='x', labelrotation=45)
            return ax
        plt.xticks(rotation=45, ha='right')
        plt.tight_layout()
        
        if output_path:
            plt.savefig(output_path, dpi=150, bbox_inches='tight')
            plt.close()
        else:
            plt.show()
    
    @staticmethod
    def plot_venn_diagram(sets_dict: Dict[str, set],
                         output_path: Optional[str] = None):
        """
        Plot Venn diagram for gene family overlap.
        
        Note: Requires matplotlib_venn for >3 sets.
        This is a simplified version.
        """
        fig, ax = plt.subplots(figsize=(8, 8))
        
        # Simple visualization for 2-3 sets
        set_names = list(sets_dict.keys())
        
        if len(set_names) == 2:
            set1, set2 = sets_dict[set_names[0]], sets_dict[set_names[1]]
            
            only1 = len(set1 - set2)
            only2 = len(set2 - set1)
            both = len(set1 & set2)
            
            ax.text(0.3, 0.5, f"{set_names[0]}\n{only1}", ha='center', fontsize=12)
            ax.text(0.7, 0.5, f"{set_names[1]}\n{only2}", ha='center', fontsize=12)
            ax.text(0.5, 0.5, f"Shared\n{both}", ha='center', fontsize=12, 
                   bbox=dict(boxstyle='round', facecolor='yellow', alpha=0.5))
        
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.axis('off')
        ax.set_title('Gene Family Overlap', fontsize=14, fontweight='bold')
        
        if output_path:
            plt.savefig(output_path, dpi=150, bbox_inches='tight')
            plt.close()
        else:
            plt.show()


class TraitCorrelationPlotter:
    """Plot correlations with traits."""
    
    @staticmethod
    def plot_trait_correlation(gene_counts: List[int],
                              trait_values: List[float],
                              trait_name: str,
                              output_path: Optional[str] = None):
        """
        Plot correlation between gene count and trait.
        
        Parameters
        ----------
        gene_counts : List[int]
            Gene copy numbers
        trait_values : List[float]
            Trait values
        trait_name : str
            Name of trait
        """
        fig, ax = plt.subplots(figsize=(8, 6))
        
        ax.scatter(gene_counts, trait_values, s=100, alpha=0.6,
                  edgecolors='black', c='steelblue')
        
        # Add regression line
        if len(gene_counts) > 2:
            z = np.polyfit(gene_counts, trait_values, 1)
            p = np.poly1d(z)
            x_line = np.linspace(min(gene_counts), max(gene_counts), 100)
            ax.plot(x_line, p(x_line), 'r--', linewidth=2, alpha=0.7)
            
            # Calculate correlation
            from scipy.stats import pearsonr
            r, p_val = pearsonr(gene_counts, trait_values)
            ax.text(0.05, 0.95, f'r = {r:.3f}\np = {p_val:.3e}',
                   transform=ax.transAxes, fontsize=10,
                   verticalalignment='top',
                   bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
        
        ax.set_xlabel('Gene Copy Number', fontsize=12, fontweight='bold')
        ax.set_ylabel(trait_name, fontsize=12, fontweight='bold')
        ax.set_title(f'Correlation: Gene Count vs {trait_name}',
                    fontsize=14, fontweight='bold')
        ax.grid(True, alpha=0.3)
        
        if output_path:
            plt.savefig(output_path, dpi=150, bbox_inches='tight')
            plt.close()
        else:
            plt.show()


if __name__ == "__main__":
    # Test code
    print("Testing Visualization Module\n")
    
    # Create output directory
    output_dir = Path("test_outputs")
    output_dir.mkdir(exist_ok=True)
    
    # Test 1: Copy number heatmap
    print("Test 1: Copy Number Heatmap")
    
    families = ['CPK', 'CBL', 'CIPK', 'CML', 'GLR']
    species = ['CHLRE', 'MARPO', 'ARATH', 'ORYSA']
    
    count_data = np.random.randint(0, 30, size=(len(families), len(species)))
    count_matrix = pd.DataFrame(count_data, index=families, columns=species)
    
    GeneFamilyPlotter.plot_copy_number_heatmap(
        count_matrix,
        output_path=str(output_dir / "copy_number_heatmap.png")
    )
    print("  Saved copy_number_heatmap.png")
    
    # Test 2: Family size distribution
    print("\nTest 2: Family Size Distribution")
    
    family_sizes = np.random.lognormal(2, 1, 100).astype(int)
    
    GeneFamilyPlotter.plot_family_size_distribution(
        family_sizes,
        output_path=str(output_dir / "family_size_dist.png")
    )
    print("  Saved family_size_dist.png")
    
    # Test 3: Presence/absence
    print("\nTest 3: Presence/Absence Matrix")
    
    pa_data = (count_data > 0).astype(int)
    pa_matrix = pd.DataFrame(pa_data, index=families, columns=species)
    
    PresenceAbsencePlotter.plot_presence_absence(
        pa_matrix,
        output_path=str(output_dir / "presence_absence.png")
    )
    print("  Saved presence_absence.png")
    
    # Test 4: Trait correlation
    print("\nTest 4: Trait Correlation")
    
    gene_counts = [2, 15, 34, 31]
    drought_tolerance = [1, 3, 7, 8]
    
    TraitCorrelationPlotter.plot_trait_correlation(
        gene_counts,
        drought_tolerance,
        "Drought Tolerance Score",
        output_path=str(output_dir / "trait_correlation.png")
    )
    print("  Saved trait_correlation.png")
    
    print("\nVisualization tests complete!")
