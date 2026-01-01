"""
Orthology Module
================

Ortholog detection and gene family clustering across plant genomes.
"""

import numpy as np
import pandas as pd
from dataclasses import dataclass
from typing import List, Dict, Optional, Set, Tuple
from pathlib import Path
import subprocess


@dataclass
class OrthologGroup:
    """Ortholog group (gene family)."""
    
    group_id: str
    genes: Dict[str, List[str]]  # species_id -> [gene_ids]
    
    # Annotation
    name: Optional[str] = None
    description: Optional[str] = None
    
    # Statistics
    n_species: Optional[int] = None
    n_genes: Optional[int] = None
    
    def __post_init__(self):
        """Calculate statistics."""
        self.n_species = len(self.genes)
        self.n_genes = sum(len(gene_list) for gene_list in self.genes.values())
    
    def get_copy_number(self, species_id: str) -> int:
        """Get copy number in a species."""
        return len(self.genes.get(species_id, []))
    
    def is_single_copy(self) -> bool:
        """Check if single-copy across all species."""
        return all(len(genes) == 1 for genes in self.genes.values())
    
    def get_species_presence(self) -> Set[str]:
        """Get set of species with this ortholog."""
        return set(self.genes.keys())
    
    def get_presence_fraction(self, total_species: int) -> float:
        """Get fraction of species with this ortholog."""
        return self.n_species / total_species if total_species > 0 else 0.0


class OrthoFinderInterface:
    """
    Interface to OrthoFinder for ortholog detection.
    
    OrthoFinder is the gold standard for orthology inference.
    """
    
    def __init__(self, orthofinder_executable: str = "orthofinder"):
        self.executable = orthofinder_executable
    
    @staticmethod
    def prepare_proteomes(proteome_dir: str, output_dir: str):
        """
        Prepare proteome files for OrthoFinder.
        
        OrthoFinder expects:
        - All proteomes in one directory
        - FASTA format
        - .fa or .fasta extension
        """
        proteome_path = Path(proteome_dir)
        output_path = Path(output_dir)
        output_path.mkdir(exist_ok=True, parents=True)
        
        # Could copy/symlink proteomes here
        print(f"Prepare proteomes in: {output_path}")
    
    @staticmethod
    def get_orthofinder_command(proteome_dir: str, 
                                output_dir: str,
                                threads: int = 4) -> str:
        """
        Generate OrthoFinder command.
        
        Example:
        ```bash
        orthofinder -f proteomes/ -o results/ -t 16
        ```
        
        Parameters
        ----------
        proteome_dir : str
            Directory with proteome FASTA files
        output_dir : str
            Output directory
        threads : int
            Number of threads
            
        Returns
        -------
        command : str
            OrthoFinder command
        """
        return f"orthofinder -f {proteome_dir} -o {output_dir} -t {threads}"
    
    @staticmethod
    def parse_orthogroups(orthogroups_file: str) -> List[OrthologGroup]:
        """
        Parse OrthoFinder Orthogroups.tsv file.
        
        Format:
        Orthogroup  Species1    Species2    Species3
        OG0000001   gene1,gene2 gene3       gene4
        
        Returns
        -------
        orthogroups : List[OrthologGroup]
            Parsed ortholog groups
        """
        orthogroups = []
        
        with open(orthogroups_file, 'r') as f:
            header = f.readline().strip().split('\t')
            species_ids = header[1:]  # First column is 'Orthogroup'
            
            for line in f:
                parts = line.strip().split('\t')
                group_id = parts[0]
                
                genes = {}
                for i, species_id in enumerate(species_ids):
                    if i + 1 < len(parts) and parts[i + 1]:
                        gene_list = parts[i + 1].split(', ')
                        genes[species_id] = gene_list
                
                og = OrthologGroup(group_id=group_id, genes=genes)
                orthogroups.append(og)
        
        return orthogroups


class BlastBasedOrthology:
    """
    Simple BLAST-based reciprocal best hit orthology.
    
    This is faster but less accurate than OrthoFinder.
    Good for quick analyses or when OrthoFinder unavailable.
    """
    
    @staticmethod
    def find_reciprocal_best_hits(blast_results_ab: pd.DataFrame,
                                  blast_results_ba: pd.DataFrame,
                                  evalue_threshold: float = 1e-10) -> pd.DataFrame:
        """
        Find reciprocal best hits between two species.
        
        Parameters
        ----------
        blast_results_ab : pd.DataFrame
            BLAST results A vs B (qseqid, sseqid, evalue, bitscore)
        blast_results_ba : pd.DataFrame
            BLAST results B vs A
        evalue_threshold : float
            E-value cutoff
            
        Returns
        -------
        rbh : pd.DataFrame
            Reciprocal best hits
        """
        # Filter by e-value
        ab_filt = blast_results_ab[blast_results_ab['evalue'] < evalue_threshold]
        ba_filt = blast_results_ba[blast_results_ba['evalue'] < evalue_threshold]
        
        # Get best hit for each query
        ab_best = ab_filt.loc[ab_filt.groupby('qseqid')['bitscore'].idxmax()]
        ba_best = ba_filt.loc[ba_filt.groupby('qseqid')['bitscore'].idxmax()]
        
        # Find reciprocal hits
        rbh = []
        for _, row in ab_best.iterrows():
            gene_a = row['qseqid']
            gene_b = row['sseqid']
            
            # Check if B->A has gene_b as query and gene_a as hit
            reverse_hit = ba_best[
                (ba_best['qseqid'] == gene_b) & 
                (ba_best['sseqid'] == gene_a)
            ]
            
            if not reverse_hit.empty:
                rbh.append({
                    'gene_a': gene_a,
                    'gene_b': gene_b,
                    'evalue_ab': row['evalue'],
                    'evalue_ba': reverse_hit.iloc[0]['evalue'],
                    'bitscore_ab': row['bitscore'],
                    'bitscore_ba': reverse_hit.iloc[0]['bitscore']
                })
        
        return pd.DataFrame(rbh)


class GeneFamilyClustering:
    """Cluster genes into families based on orthology."""
    
    @staticmethod
    def cluster_by_connectivity(orthogroups: List[OrthologGroup],
                                min_species: int = 2) -> List[OrthologGroup]:
        """
        Filter orthogroups by species representation.
        
        Parameters
        ----------
        orthogroups : List[OrthologGroup]
            All orthogroups
        min_species : int
            Minimum number of species
            
        Returns
        -------
        filtered : List[OrthologGroup]
            Filtered orthogroups
        """
        return [og for og in orthogroups if og.n_species >= min_species]
    
    @staticmethod
    def identify_core_orthologs(orthogroups: List[OrthologGroup],
                                total_species: int,
                                presence_threshold: float = 0.9) -> List[OrthologGroup]:
        """
        Identify core orthologs present in most species.
        
        Parameters
        ----------
        orthogroups : List[OrthologGroup]
            All orthogroups
        total_species : int
            Total number of species
        presence_threshold : float
            Minimum fraction of species (0-1)
            
        Returns
        -------
        core : List[OrthologGroup]
            Core orthogroups
        """
        min_species = int(total_species * presence_threshold)
        return [og for og in orthogroups if og.n_species >= min_species]
    
    @staticmethod
    def identify_single_copy_orthologs(orthogroups: List[OrthologGroup]) -> List[OrthologGroup]:
        """
        Identify single-copy orthologs.
        
        These are useful for phylogenetic inference.
        """
        return [og for og in orthogroups if og.is_single_copy()]


class OrthologyDatabase:
    """Database of ortholog groups."""
    
    def __init__(self):
        self.orthogroups: Dict[str, OrthologGroup] = {}
        self.species_ids: Set[str] = set()
    
    def add_orthogroup(self, og: OrthologGroup):
        """Add orthogroup to database."""
        self.orthogroups[og.group_id] = og
        self.species_ids.update(og.genes.keys())
    
    def get_orthogroup(self, group_id: str) -> Optional[OrthologGroup]:
        """Get orthogroup by ID."""
        return self.orthogroups.get(group_id)
    
    def get_orthogroups_for_species(self, species_id: str) -> List[OrthologGroup]:
        """Get all orthogroups containing a species."""
        return [og for og in self.orthogroups.values() 
                if species_id in og.genes]
    
    def get_gene_count_matrix(self) -> pd.DataFrame:
        """
        Get gene count matrix (orthogroups × species).
        
        Returns
        -------
        matrix : pd.DataFrame
            Rows = orthogroups, Columns = species, Values = copy number
        """
        species_list = sorted(self.species_ids)
        
        data = []
        for og in self.orthogroups.values():
            row = [og.get_copy_number(sp) for sp in species_list]
            data.append(row)
        
        return pd.DataFrame(
            data,
            index=[og.group_id for og in self.orthogroups.values()],
            columns=species_list
        )
    
    def get_presence_absence_matrix(self) -> pd.DataFrame:
        """
        Get presence/absence matrix (1/0).
        
        Returns
        -------
        matrix : pd.DataFrame
            Binary matrix (1 = present, 0 = absent)
        """
        count_matrix = self.get_gene_count_matrix()
        return (count_matrix > 0).astype(int)
    
    def get_statistics(self) -> Dict:
        """Get database statistics."""
        return {
            'n_orthogroups': len(self.orthogroups),
            'n_species': len(self.species_ids),
            'single_copy_orthologs': sum(1 for og in self.orthogroups.values() 
                                        if og.is_single_copy()),
            'core_orthologs': sum(1 for og in self.orthogroups.values()
                                if og.n_species == len(self.species_ids))
        }
    
    def __len__(self):
        return len(self.orthogroups)


if __name__ == "__main__":
    # Test code
    print("Testing Orthology Module\n")
    
    # Test 1: Create example orthogroups
    print("Test 1: Orthogroup Creation")
    
    og1 = OrthologGroup(
        group_id="OG0000001",
        genes={
            'ARATH': ['AT1G01010'],
            'ORYSA': ['LOC_Os01g01010'],
            'MARPO': ['Mapoly0001s0001']
        },
        name="CPK1",
        description="Calcium-dependent protein kinase 1"
    )
    
    print(f"  {og1.group_id}: {og1.n_species} species, {og1.n_genes} genes")
    print(f"  Single-copy: {og1.is_single_copy()}")
    
    # Test 2: Multi-copy orthogroup
    print("\nTest 2: Multi-Copy Orthogroup")
    
    og2 = OrthologGroup(
        group_id="OG0000002",
        genes={
            'ARATH': ['AT1G05410', 'AT1G18890', 'AT2G17290'],
            'ORYSA': ['LOC_Os01g55450', 'LOC_Os02g12345'],
            'MARPO': ['Mapoly0003s0025']
        },
        name="CPK_family"
    )
    
    print(f"  {og2.group_id}: {og2.n_species} species, {og2.n_genes} genes")
    print(f"  Single-copy: {og2.is_single_copy()}")
    print(f"  Arabidopsis copies: {og2.get_copy_number('ARATH')}")
    
    # Test 3: Orthology database
    print("\nTest 3: Orthology Database")
    
    db = OrthologyDatabase()
    db.add_orthogroup(og1)
    db.add_orthogroup(og2)
    
    print(f"  Database size: {len(db)} orthogroups")
    print(f"  Species: {len(db.species_ids)}")
    
    # Test 4: Gene count matrix
    print("\nTest 4: Gene Count Matrix")
    
    count_matrix = db.get_gene_count_matrix()
    print("  Count matrix:")
    print(count_matrix)
    
    # Test 5: Presence/absence matrix
    print("\nTest 5: Presence/Absence Matrix")
    
    pa_matrix = db.get_presence_absence_matrix()
    print("  Presence/Absence matrix:")
    print(pa_matrix)
    
    # Test 6: Statistics
    print("\nTest 6: Database Statistics")
    
    stats = db.get_statistics()
    for key, value in stats.items():
        print(f"  {key}: {value}")
    
    # Test 7: Clustering
    print("\nTest 7: Gene Family Clustering")
    
    orthogroups = [og1, og2]
    single_copy = GeneFamilyClustering.identify_single_copy_orthologs(orthogroups)
    print(f"  Single-copy orthologs: {len(single_copy)}")
    
    core = GeneFamilyClustering.identify_core_orthologs(orthogroups, total_species=3)
    print(f"  Core orthologs (100%): {len(core)}")
    
    print("\nTest complete!")
