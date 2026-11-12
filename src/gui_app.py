"""
Main GUI Application
====================

Tabbed GUI interface for Calcium Phylogenomics - analyzing Ca²⁺ signaling evolution
across 1000+ plant genomes.
"""

import tkinter as tk
from tkinter import ttk, filedialog, messagebox, scrolledtext
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure
import sys
from pathlib import Path

# Add src to path
sys.path.insert(0, str(Path(__file__).parent))

from genome_data import (GenomeDatabase, Species, TaxonomyHelper, 
                         Ca2SignalingGenes, GeneFamily, create_example_database)
from orthology import (OrthologGroup, OrthologyDatabase, OrthoFinderInterface,
                      GeneFamilyClustering)
from gene_family_evolution import (GeneFamilyProfile, ExpansionContractionAnalyzer,
                                   CladSpecificAnalyzer, FunctionalEnrichmentAnalyzer,
                                   EvolutionaryRateAnalyzer)
from visualization import (GeneFamilyPlotter, PresenceAbsencePlotter,
                          TraitCorrelationPlotter)
from example_data import (EXAMPLE_BRANCH_LENGTHS, EXAMPLE_COPY_NUMBERS, EXAMPLE_DROUGHT_SCORES,
                          example_counts)


class CalciumPhylogenomicsGUI:
    """Main GUI application for Calcium Phylogenomics."""
    
    def __init__(self, root):
        self.root = root
        self.root.title("Calcium Phylogenomics v1.0 - Evolution of Ca²⁺ Signaling")
        self.root.geometry("1400x900")
        
        # Initialize data structures
        self.genome_db = GenomeDatabase()
        self.orthology_db = OrthologyDatabase()
        self.gene_families = {}  # family_id -> GeneFamilyProfile
        
        # Output directory
        self.output_dir = Path("results")
        self.output_dir.mkdir(exist_ok=True)
        
        # Create GUI
        self.create_menu()
        self.create_notebook()
        
        # Status bar
        self.status_var = tk.StringVar(value="Ready - Load genome database to begin")
        status_bar = ttk.Label(root, textvariable=self.status_var, relief=tk.SUNKEN)
        status_bar.pack(side=tk.BOTTOM, fill=tk.X)
    
    def create_menu(self):
        """Create menu bar."""
        menubar = tk.Menu(self.root)
        self.root.config(menu=menubar)
        
        # File menu
        file_menu = tk.Menu(menubar, tearoff=0)
        menubar.add_cascade(label="File", menu=file_menu)
        file_menu.add_command(label="Load Example Database", command=self.load_example_database)
        file_menu.add_command(label="Load Genome Database (CSV)", command=self.load_genome_database)
        file_menu.add_separator()
        file_menu.add_command(label="Export Results", command=self.export_results)
        file_menu.add_separator()
        file_menu.add_command(label="Exit", command=self.root.quit)
        
        # Help menu
        help_menu = tk.Menu(menubar, tearoff=0)
        menubar.add_cascade(label="Help", menu=help_menu)
        help_menu.add_command(label="About", command=self.show_about)
        help_menu.add_command(label="Workflow Guide", command=self.show_workflow)
        help_menu.add_command(label="Ca²⁺ Gene Families", command=self.show_gene_families)
    
    def create_notebook(self):
        """Create tabbed interface."""
        self.notebook = ttk.Notebook(self.root)
        self.notebook.pack(fill=tk.BOTH, expand=True, padx=5, pady=5)
        
        # Create tabs
        self.create_genome_tab()
        self.create_orthology_tab()
        self.create_evolution_tab()
        self.create_traits_tab()
        self.create_visualization_tab()
    
    def create_genome_tab(self):
        """Create genome database tab."""
        tab = ttk.Frame(self.notebook)
        self.notebook.add(tab, text="1. Genome Database")
        
        # Left panel: Controls
        left_panel = ttk.Frame(tab, width=300)
        left_panel.pack(side=tk.LEFT, fill=tk.Y, padx=5, pady=5)
        left_panel.pack_propagate(False)
        
        ttk.Label(left_panel, text="Genome Database", 
                 font=('Arial', 12, 'bold')).pack(pady=5)
        
        ttk.Button(left_panel, text="Load Example Database",
                  command=self.load_example_database).pack(pady=5, fill=tk.X)
        
        ttk.Button(left_panel, text="Load from CSV",
                  command=self.load_genome_database).pack(pady=5, fill=tk.X)
        
        ttk.Separator(left_panel, orient=tk.HORIZONTAL).pack(fill=tk.X, pady=10)
        
        # Database info
        ttk.Label(left_panel, text="Database Statistics:", 
                 font=('Arial', 10, 'bold')).pack(pady=5)
        
        self.genome_stats_text = scrolledtext.ScrolledText(left_panel, width=35, height=15)
        self.genome_stats_text.pack(fill=tk.BOTH, expand=True)
        
        ttk.Separator(left_panel, orient=tk.HORIZONTAL).pack(fill=tk.X, pady=10)
        
        # Query by clade
        ttk.Label(left_panel, text="Query by Clade:", 
                 font=('Arial', 10, 'bold')).pack(pady=5)
        
        self.clade_var = tk.StringVar()
        clade_combo = ttk.Combobox(left_panel, textvariable=self.clade_var, width=30)
        clade_combo['values'] = ['All', 'Chlorophyta', 'Bryophytes', 'Lycophytes',
                                  'Gymnosperms', 'Monocots', 'Eudicots']
        clade_combo.current(0)
        clade_combo.pack(pady=5)
        
        ttk.Button(left_panel, text="Filter by Clade",
                  command=self.filter_by_clade).pack(pady=5, fill=tk.X)
        
        # Right panel: Display
        right_panel = ttk.Frame(tab)
        right_panel.pack(side=tk.RIGHT, fill=tk.BOTH, expand=True, padx=5, pady=5)
        
        ttk.Label(right_panel, text="Species Database", 
                 font=('Arial', 12, 'bold')).pack(pady=5)
        
        self.genome_display_text = scrolledtext.ScrolledText(right_panel, width=80, height=35)
        self.genome_display_text.pack(fill=tk.BOTH, expand=True)
    
    def create_orthology_tab(self):
        """Create orthology analysis tab."""
        tab = ttk.Frame(self.notebook)
        self.notebook.add(tab, text="2. Orthology")
        
        # Left panel
        left_panel = ttk.Frame(tab, width=300)
        left_panel.pack(side=tk.LEFT, fill=tk.Y, padx=5, pady=5)
        left_panel.pack_propagate(False)
        
        ttk.Label(left_panel, text="Orthology Analysis", 
                 font=('Arial', 12, 'bold')).pack(pady=5)
        
        info_text = ("OrthoFinder interface for ortholog\n"
                    "detection across genomes.\n\n"
                    "Run OrthoFinder externally, then\n"
                    "load results here.")
        
        ttk.Label(left_panel, text=info_text, justify=tk.LEFT).pack(pady=10)
        
        ttk.Button(left_panel, text="Generate OrthoFinder Command",
                  command=self.generate_orthofinder_command).pack(pady=5, fill=tk.X)
        
        ttk.Button(left_panel, text="Load Orthogroups (Demo)",
                  command=self.load_example_orthogroups).pack(pady=5, fill=tk.X)
        
        ttk.Separator(left_panel, orient=tk.HORIZONTAL).pack(fill=tk.X, pady=10)
        
        ttk.Label(left_panel, text="Analysis Options:", 
                 font=('Arial', 10, 'bold')).pack(pady=5)
        
        ttk.Button(left_panel, text="Identify Core Orthologs",
                  command=self.identify_core_orthologs).pack(pady=5, fill=tk.X)
        
        ttk.Button(left_panel, text="Identify Single-Copy Orthologs",
                  command=self.identify_single_copy).pack(pady=5, fill=tk.X)
        
        ttk.Button(left_panel, text="Get Gene Count Matrix",
                  command=self.show_count_matrix).pack(pady=5, fill=tk.X)
        
        ttk.Separator(left_panel, orient=tk.HORIZONTAL).pack(fill=tk.X, pady=10)
        
        self.ortho_stats_text = scrolledtext.ScrolledText(left_panel, width=35, height=12)
        self.ortho_stats_text.pack(fill=tk.BOTH, expand=True)
        
        # Right panel
        right_panel = ttk.Frame(tab)
        right_panel.pack(side=tk.RIGHT, fill=tk.BOTH, expand=True, padx=5, pady=5)
        
        ttk.Label(right_panel, text="Orthogroups", 
                 font=('Arial', 12, 'bold')).pack(pady=5)
        
        self.ortho_display_text = scrolledtext.ScrolledText(right_panel, width=80, height=35)
        self.ortho_display_text.pack(fill=tk.BOTH, expand=True)
    
    def create_evolution_tab(self):
        """Create gene family evolution tab."""
        tab = ttk.Frame(self.notebook)
        self.notebook.add(tab, text="3. Gene Family Evolution")
        
        # Left panel
        left_panel = ttk.Frame(tab, width=300)
        left_panel.pack(side=tk.LEFT, fill=tk.Y, padx=5, pady=5)
        left_panel.pack_propagate(False)
        
        ttk.Label(left_panel, text="Evolution Analysis", 
                 font=('Arial', 12, 'bold')).pack(pady=5)
        
        # Family selection
        ttk.Label(left_panel, text="Select Gene Family:", 
                 font=('Arial', 10, 'bold')).pack(pady=5)
        
        self.family_var = tk.StringVar()
        family_combo = ttk.Combobox(left_panel, textvariable=self.family_var, width=30)
        
        # Get Ca2+ signaling families
        families = Ca2SignalingGenes.get_all_families()
        family_combo['values'] = list(families.keys())
        if families:
            family_combo.current(0)
        family_combo.pack(pady=5)
        
        ttk.Button(left_panel, text="Analyze Family Evolution",
                  command=self.analyze_family_evolution).pack(pady=5, fill=tk.X)
        
        ttk.Separator(left_panel, orient=tk.HORIZONTAL).pack(fill=tk.X, pady=10)
        
        ttk.Label(left_panel, text="Analysis Tools:", 
                 font=('Arial', 10, 'bold')).pack(pady=5)
        
        ttk.Button(left_panel, text="Detect Expansions",
                  command=self.detect_expansions).pack(pady=5, fill=tk.X)
        
        ttk.Button(left_panel, text="Test Clade-Specific Patterns",
                  command=self.test_clade_specific).pack(pady=5, fill=tk.X)
        
        ttk.Button(left_panel, text="Calculate Birth-Death Rates",
                  command=self.calculate_birth_death).pack(pady=5, fill=tk.X)
        
        ttk.Separator(left_panel, orient=tk.HORIZONTAL).pack(fill=tk.X, pady=10)
        
        self.evolution_stats_text = scrolledtext.ScrolledText(left_panel, width=35, height=12)
        self.evolution_stats_text.pack(fill=tk.BOTH, expand=True)
        
        # Right panel
        right_panel = ttk.Frame(tab)
        right_panel.pack(side=tk.RIGHT, fill=tk.BOTH, expand=True, padx=5, pady=5)
        
        ttk.Label(right_panel, text="Evolutionary Analysis Results", 
                 font=('Arial', 12, 'bold')).pack(pady=5)
        
        self.evolution_display_text = scrolledtext.ScrolledText(right_panel, width=80, height=35)
        self.evolution_display_text.pack(fill=tk.BOTH, expand=True)
    
    def create_traits_tab(self):
        """Create trait correlation tab."""
        tab = ttk.Frame(self.notebook)
        self.notebook.add(tab, text="4. Trait Correlation")
        
        # Left panel
        left_panel = ttk.Frame(tab, width=300)
        left_panel.pack(side=tk.LEFT, fill=tk.Y, padx=5, pady=5)
        left_panel.pack_propagate(False)
        
        ttk.Label(left_panel, text="Trait Analysis", 
                 font=('Arial', 12, 'bold')).pack(pady=5)
        
        # Trait selection
        ttk.Label(left_panel, text="Select Trait:", 
                 font=('Arial', 10, 'bold')).pack(pady=5)
        
        self.trait_var = tk.StringVar()
        trait_combo = ttk.Combobox(left_panel, textvariable=self.trait_var, width=30)
        trait_combo['values'] = ['Drought Tolerance', 'Salt Tolerance', 'Root Complexity',
                                  'Genome Size', 'Land Plant']
        trait_combo.current(0)
        trait_combo.pack(pady=5)
        
        ttk.Button(left_panel, text="Test Correlation",
                  command=self.test_trait_correlation).pack(pady=5, fill=tk.X)
        
        ttk.Separator(left_panel, orient=tk.HORIZONTAL).pack(fill=tk.X, pady=10)
        
        ttk.Label(left_panel, text="Example Analyses:", 
                 font=('Arial', 10, 'bold')).pack(pady=5)
        
        ttk.Button(left_panel, text="CPK vs Drought",
                  command=self.analyze_cpk_drought).pack(pady=5, fill=tk.X)
        
        ttk.Button(left_panel, text="Land Plant Innovations",
                  command=self.analyze_land_innovations).pack(pady=5, fill=tk.X)
        
        ttk.Separator(left_panel, orient=tk.HORIZONTAL).pack(fill=tk.X, pady=10)
        
        self.trait_stats_text = scrolledtext.ScrolledText(left_panel, width=35, height=15)
        self.trait_stats_text.pack(fill=tk.BOTH, expand=True)
        
        # Right panel
        right_panel = ttk.Frame(tab)
        right_panel.pack(side=tk.RIGHT, fill=tk.BOTH, expand=True, padx=5, pady=5)
        
        ttk.Label(right_panel, text="Trait Correlation Results", 
                 font=('Arial', 12, 'bold')).pack(pady=5)
        
        self.trait_display_text = scrolledtext.ScrolledText(right_panel, width=80, height=35)
        self.trait_display_text.pack(fill=tk.BOTH, expand=True)
    
    def create_visualization_tab(self):
        """Create visualization tab."""
        tab = ttk.Frame(self.notebook)
        self.notebook.add(tab, text="5. Visualizations")
        
        # Left panel
        left_panel = ttk.Frame(tab, width=300)
        left_panel.pack(side=tk.LEFT, fill=tk.Y, padx=5, pady=5)
        left_panel.pack_propagate(False)
        
        ttk.Label(left_panel, text="Generate Plots", 
                 font=('Arial', 12, 'bold')).pack(pady=5)
        
        ttk.Button(left_panel, text="Copy Number Heatmap",
                  command=self.plot_copy_number_heatmap).pack(pady=5, fill=tk.X)
        
        ttk.Button(left_panel, text="Family Size Distribution",
                  command=self.plot_family_size_dist).pack(pady=5, fill=tk.X)
        
        ttk.Button(left_panel, text="Presence/Absence Matrix",
                  command=self.plot_presence_absence).pack(pady=5, fill=tk.X)
        
        ttk.Button(left_panel, text="Trait Correlation",
                  command=self.plot_trait_correlation).pack(pady=5, fill=tk.X)
        
        ttk.Separator(left_panel, orient=tk.HORIZONTAL).pack(fill=tk.X, pady=10)
        
        ttk.Label(left_panel, text="Export:", 
                 font=('Arial', 10, 'bold')).pack(pady=5)
        
        ttk.Button(left_panel, text="Save All Plots",
                  command=self.save_all_plots).pack(pady=5, fill=tk.X)
        
        ttk.Button(left_panel, text="Generate Report",
                  command=self.generate_report).pack(pady=5, fill=tk.X)
        
        # Right panel
        right_panel = ttk.Frame(tab)
        right_panel.pack(side=tk.RIGHT, fill=tk.BOTH, expand=True, padx=5, pady=5)
        
        ttk.Label(right_panel, text="Visualization", 
                 font=('Arial', 12, 'bold')).pack(pady=5)
        
        self.vis_figure = Figure(figsize=(10, 8))
        self.vis_canvas = FigureCanvasTkAgg(self.vis_figure, right_panel)
        self.vis_canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
    
    # Callback methods
    
    def load_example_database(self):
        """Load example genome database."""
        self.genome_db = create_example_database()
        self.status_var.set(f"Loaded {len(self.genome_db)} example species")
        self.update_genome_display()
        messagebox.showinfo("Success", f"Loaded {len(self.genome_db)} example species!")
    
    def load_genome_database(self):
        """Load genome database from CSV."""
        filename = filedialog.askopenfilename(
            title="Load Genome Database",
            filetypes=[("CSV files", "*.csv"), ("All files", "*.*")]
        )
        if filename:
            try:
                self.genome_db.load_from_csv(filename)
                self.status_var.set(f"Loaded {len(self.genome_db)} species")
                self.update_genome_display()
                messagebox.showinfo("Success", f"Loaded {len(self.genome_db)} species!")
            except Exception as e:
                messagebox.showerror("Error", f"Failed to load:\n{str(e)}")
    
    def update_genome_display(self):
        """Update genome database display."""
        self.genome_display_text.delete(1.0, tk.END)
        
        if len(self.genome_db) == 0:
            self.genome_display_text.insert(tk.END, 
                "No genomes loaded. Use File menu to load database.")
            return
        
        df = self.genome_db.to_dataframe()
        self.genome_display_text.insert(tk.END, df.to_string())
        
        # Update stats
        self.genome_stats_text.delete(1.0, tk.END)
        
        clades = df['clade'].value_counts()
        
        stats = f"""DATABASE STATISTICS:

Total species: {len(self.genome_db)}

By clade:
"""
        for clade, count in clades.items():
            stats += f"  {clade}: {count}\n"
        
        stats += f"""
Mean genome size: {df['genome_size_mb'].mean():.1f} Mb
Mean gene count: {df['n_genes'].mean():.0f}

Taxonomic sampling:
  Land plants: {sum(1 for s in self.genome_db if TaxonomyHelper.is_land_plant(s.clade))}
  Angiosperms: {sum(1 for s in self.genome_db if TaxonomyHelper.is_angiosperm(s.clade))}
"""
        
        self.genome_stats_text.insert(tk.END, stats)
    
    def filter_by_clade(self):
        """Filter species by clade."""
        if len(self.genome_db) == 0:
            messagebox.showwarning("Warning", "Load database first")
            return
        
        clade = self.clade_var.get()
        
        if clade == 'All':
            self.update_genome_display()
        else:
            species_list = self.genome_db.get_by_clade(clade)
            
            self.genome_display_text.delete(1.0, tk.END)
            
            if not species_list:
                self.genome_display_text.insert(tk.END, f"No species in clade: {clade}")
            else:
                result = f"Species in {clade} ({len(species_list)}):\n\n"
                for s in species_list:
                    result += f"{s.species_id}\t{s.scientific_name}\t{s.n_genes} genes\n"
                self.genome_display_text.insert(tk.END, result)
    
    def generate_orthofinder_command(self):
        """Generate OrthoFinder command."""
        if len(self.genome_db) == 0:
            messagebox.showwarning("Warning", "Load database first")
            return
        
        cmd = OrthoFinderInterface.get_orthofinder_command(
            "proteomes/",
            "orthology_results/",
            threads=32
        )
        
        dialog = tk.Toplevel(self.root)
        dialog.title("OrthoFinder Command")
        dialog.geometry("600x200")
        
        ttk.Label(dialog, text="Run this command to detect orthologs:",
                 font=('Arial', 10, 'bold')).pack(pady=10)
        
        text_widget = scrolledtext.ScrolledText(dialog, width=70, height=6)
        text_widget.pack(fill=tk.BOTH, expand=True, padx=10, pady=10)
        text_widget.insert(tk.END, cmd)
        text_widget.config(state=tk.DISABLED)
        
        ttk.Button(dialog, text="Copy to Clipboard",
                  command=lambda: self.root.clipboard_append(cmd)).pack(pady=5)
    
    def load_example_orthogroups(self):
        """Load example orthogroups (demo mode)."""
        if len(self.genome_db) == 0:
            messagebox.showwarning("Warning", "Load genome database first")
            return
        
        self.status_var.set("Creating example orthogroups...")
        self.root.update()
        
        # Create example CPK family
        cpk = OrthologGroup(
            group_id="OG0000001",
            genes={
                'CHLRE': ['CHLRE_01234', 'CHLRE_05678'],
                'MARPO': ['MARPO_' + str(i) for i in range(1, 16)],
                'ARATH': ['AT' + str(i) + 'G12345' for i in range(1, 35)],
                'ORYSA': ['LOC_Os' + str(i%12+1).zfill(2) + 'g12345' for i in range(31)]
            },
            name="CPK",
            description="Calcium-dependent protein kinase"
        )
        
        # Create example CBL family
        cbl = OrthologGroup(
            group_id="OG0000002",
            genes={
                'CHLRE': [],
                'MARPO': ['MARPO_CBL' + str(i) for i in range(1, 6)],
                'ARATH': ['AT' + str(i) + 'G22222' for i in range(1, 11)],
                'ORYSA': ['LOC_Os' + str(i%12+1).zfill(2) + 'g22222' for i in range(10)]
            },
            name="CBL",
            description="Calcineurin B-like"
        )
        
        self.orthology_db = OrthologyDatabase()
        self.orthology_db.add_orthogroup(cpk)
        self.orthology_db.add_orthogroup(cbl)
        
        self.status_var.set(f"Loaded {len(self.orthology_db)} example orthogroups")
        self.update_orthology_display()
        
        messagebox.showinfo("Success", f"Created {len(self.orthology_db)} example orthogroups!")
    
    def update_orthology_display(self):
        """Update orthology display."""
        self.ortho_display_text.delete(1.0, tk.END)
        
        if len(self.orthology_db) == 0:
            self.ortho_display_text.insert(tk.END, 
                "No orthogroups loaded. Load OrthoFinder results or use demo mode.")
            return
        
        result = "ORTHOGROUPS:\n\n"
        
        for og in list(self.orthology_db.orthogroups.values())[:10]:
            result += f"{og.group_id}: {og.name or 'Unknown'}\n"
            result += f"  Species: {og.n_species}\n"
            result += f"  Total genes: {og.n_genes}\n"
            result += f"  Single-copy: {og.is_single_copy()}\n"
            
            for species, genes in list(og.genes.items())[:5]:
                result += f"    {species}: {len(genes)} genes\n"
            result += "\n"
        
        self.ortho_display_text.insert(tk.END, result)
        
        # Update stats
        self.ortho_stats_text.delete(1.0, tk.END)
        stats = self.orthology_db.get_statistics()
        
        stats_text = f"""ORTHOLOGY STATISTICS:

Orthogroups: {stats['n_orthogroups']}
Species: {stats['n_species']}

Single-copy orthologs: {stats['single_copy_orthologs']}
Core orthologs: {stats['core_orthologs']}

Useful for:
- Phylogenetic trees (single-copy)
- Gene family analysis (all)
- Comparative genomics
"""
        self.ortho_stats_text.insert(tk.END, stats_text)
    
    def identify_core_orthologs(self):
        """Identify core orthologs."""
        if len(self.orthology_db) == 0:
            messagebox.showwarning("Warning", "Load orthogroups first")
            return
        
        total_species = len(self.orthology_db.species_ids)
        orthogroups = list(self.orthology_db.orthogroups.values())
        
        core = GeneFamilyClustering.identify_core_orthologs(
            orthogroups, total_species, presence_threshold=0.9
        )
        
        messagebox.showinfo("Core Orthologs",
                          f"Found {len(core)} core orthologs\n"
                          f"(present in ≥90% of {total_species} species)")
    
    def identify_single_copy(self):
        """Identify single-copy orthologs."""
        if len(self.orthology_db) == 0:
            messagebox.showwarning("Warning", "Load orthogroups first")
            return
        
        orthogroups = list(self.orthology_db.orthogroups.values())
        single_copy = GeneFamilyClustering.identify_single_copy_orthologs(orthogroups)
        
        messagebox.showinfo("Single-Copy Orthologs",
                          f"Found {len(single_copy)} single-copy orthologs\n"
                          f"(useful for phylogenetic tree construction)")
    
    def show_count_matrix(self):
        """Show gene count matrix."""
        if len(self.orthology_db) == 0:
            messagebox.showwarning("Warning", "Load orthogroups first")
            return
        
        matrix = self.orthology_db.get_gene_count_matrix()
        
        dialog = tk.Toplevel(self.root)
        dialog.title("Gene Count Matrix")
        dialog.geometry("800x600")
        
        text_widget = scrolledtext.ScrolledText(dialog, width=90, height=35)
        text_widget.pack(fill=tk.BOTH, expand=True, padx=10, pady=10)
        text_widget.insert(tk.END, matrix.to_string())
        text_widget.config(state=tk.DISABLED)
    
    def analyze_family_evolution(self):
        """Analyze gene family evolution."""
        if len(self.genome_db) == 0:
            messagebox.showwarning("Warning", "Load genome database first")
            return
        
        family_id = self.family_var.get()
        if not family_id:
            messagebox.showwarning("Warning", "Select a gene family")
            return
        
        # Illustrative example counts (src/example_data.py); only families the example has
        example = example_counts(family_id)
        if example is None:
            messagebox.showwarning(
                "Warning",
                f"No example copy numbers for {family_id}. The built-in (illustrative) example has: "
                + ", ".join(EXAMPLE_COPY_NUMBERS))
            return
        
        # Filter to available species
        copy_numbers = {sp: count for sp, count in example.items() 
                       if self.genome_db.get_species(sp)}
        
        if not copy_numbers:
            messagebox.showwarning("Warning", "No data for selected family")
            return
        
        profile = GeneFamilyProfile(
            family_id=family_id,
            family_name=Ca2SignalingGenes.get_all_families().get(family_id, family_id),
            copy_numbers=copy_numbers
        )
        
        self.gene_families[family_id] = profile
        
        self.evolution_display_text.delete(1.0, tk.END)
        
        max_species, max_count = profile.get_max_copy_number()
        
        result = f"""GENE FAMILY EVOLUTION: {profile.family_name}

Family ID: {profile.family_id}

Copy Numbers:
"""
        for sp, count in sorted(copy_numbers.items(), key=lambda x: x[1]):
            species = self.genome_db.get_species(sp)
            clade = species.clade if species else "Unknown"
            result += f"  {sp} ({clade}): {count} copies\n"
        
        result += f"""
Statistics:
  Mean: {profile.mean_copy_number:.1f} copies
  Variance: {profile.variance:.1f}
  Maximum: {max_species} with {max_count} copies
  Expansion score: {profile.get_expansion_score():.2f}
"""
        
        self.evolution_display_text.insert(tk.END, result)
        
        messagebox.showinfo("Success", f"Analyzed {family_id} family evolution")
    
    def detect_expansions(self):
        """Detect gene family expansions."""
        family_id = self.family_var.get()
        
        if family_id not in self.gene_families:
            messagebox.showwarning("Warning", "Analyze family first")
            return
        
        profile = self.gene_families[family_id]
        
        analyzer = ExpansionContractionAnalyzer()
        expansions = analyzer.detect_expansions(
            profile.copy_numbers,
            ancestral_count=2,
            fold_change_threshold=2.0
        )
        
        result = f"EXPANSION DETECTION: {family_id}\n\n"
        result += f"Detected {len(expansions)} expanded lineages:\n\n"
        
        for species, count in sorted(expansions, key=lambda x: x[1]):
            fold = count / 2
            result += f"  {species}: {count} copies ({fold:.1f}× expansion)\n"
        
        # Append to display
        self.evolution_display_text.insert(tk.END, "\n" + "="*60 + "\n" + result)
    
    def test_clade_specific(self):
        """Test clade-specific expansion patterns."""
        family_id = self.family_var.get()
        
        if family_id not in self.gene_families:
            messagebox.showwarning("Warning", "Analyze family first")
            return
        
        profile = self.gene_families[family_id]
        
        # Build species to clade mapping
        species_to_clade = {}
        for sp in profile.copy_numbers.keys():
            species = self.genome_db.get_species(sp)
            if species:
                species_to_clade[sp] = species.clade
        
        analyzer = CladSpecificAnalyzer()
        
        # Test each clade
        result = f"CLADE-SPECIFIC ANALYSIS: {family_id}\n\n"
        
        test_clades = ['Eudicots', 'Monocots', 'Bryophytes']
        
        for clade in test_clades:
            test = analyzer.test_clade_expansion(
                profile.copy_numbers,
                species_to_clade,
                clade
            )
            
            result += f"{clade}:\n"
            result += f"  Mean in clade: {test['mean_in_clade']:.1f}\n"
            result += f"  Mean outside: {test['mean_out_clade']:.1f}\n"
            
            if test['p_value']:
                result += f"  P-value: {test['p_value']:.4f}\n"
                result += f"  Significant: {test['significant']}\n"
                result += f"  Fold-change: {test['fold_change']:.2f}×\n"
            result += "\n"
        
        self.evolution_display_text.insert(tk.END, "\n" + "="*60 + "\n" + result)
    
    def calculate_birth_death(self):
        """Calculate birth-death rates."""
        family_id = self.family_var.get()
        
        if family_id not in self.gene_families:
            messagebox.showwarning("Warning", "Analyze family first")
            return
        
        profile = self.gene_families[family_id]
        
        # Illustrative example branch lengths (src/example_data.py)
        branch_lengths = EXAMPLE_BRANCH_LENGTHS
        
        analyzer = EvolutionaryRateAnalyzer()
        rates = analyzer.calculate_birth_death_rates(
            profile.copy_numbers,
            branch_lengths,
            ancestral_count=2
        )
        
        result = f"BIRTH-DEATH RATES: {family_id}\n\n"
        result += f"Birth rate: {rates['birth_rate']:.3f} genes/substitution\n"
        result += f"Death rate: {rates['death_rate']:.3f} genes/substitution\n"
        result += f"Net rate: {rates['net_rate']:.3f} genes/substitution\n"
        result += f"Total change: {rates['total_change']} genes\n"
        result += f"Total time: {rates['total_time']:.2f} substitutions\n"
        
        self.evolution_display_text.insert(tk.END, "\n" + "="*60 + "\n" + result)
    
    def test_trait_correlation(self):
        """Test gene count vs trait correlation."""
        messagebox.showinfo("Info", "Select a specific analysis (e.g., CPK vs Drought)")
    
    def analyze_cpk_drought(self):
        """Analyze CPK count vs drought tolerance."""
        if len(self.genome_db) == 0:
            messagebox.showwarning("Warning", "Load database first")
            return
        
        # Illustrative example values (src/example_data.py), not results
        cpk_counts = example_counts('CPK')
        drought_scores = EXAMPLE_DROUGHT_SCORES
        
        gene_counts = [cpk_counts[sp] for sp in drought_scores.keys()]
        drought_vals = list(drought_scores.values())
        
        from scipy.stats import pearsonr
        r, p_val = pearsonr(gene_counts, drought_vals)
        
        result = """CPK COUNT vs DROUGHT TOLERANCE (illustrative example values, not results)

Hypothesis: More CPK genes → better drought tolerance

Data:
"""
        for sp in cpk_counts.keys():
            result += f"  {sp}: {cpk_counts[sp]} CPKs, drought={drought_scores[sp]}\n"
        
        result += f"""
Correlation:
  Pearson r: {r:.3f}
  P-value: {p_val:.4f}
  Significant: {p_val < 0.05}

Interpretation:
"""
        if p_val < 0.05:
            result += f"  Strong positive correlation (r={r:.2f}, p<0.05)\n"
            result += "  CPK expansion is associated with drought tolerance\n"
        else:
            result += "  Correlation not statistically significant\n"
        
        self.trait_display_text.delete(1.0, tk.END)
        self.trait_display_text.insert(tk.END, result)
        
        # Update stats
        self.trait_stats_text.delete(1.0, tk.END)
        self.trait_stats_text.insert(tk.END, f"""CORRELATION SUMMARY:

r = {r:.3f}
p = {p_val:.4f}
n = {len(gene_counts)}

Effect size: {'Large' if abs(r) > 0.5 else 'Medium' if abs(r) > 0.3 else 'Small'}
""")
    
    def analyze_land_innovations(self):
        """Analyze land plant innovations."""
        result = """LAND PLANT INNOVATIONS (hypotheses and illustrative example numbers, not results)

Patterns this toolkit is meant to test:

CPK Family:
  Algae: 2 copies
  Land plants: 15-34 copies
  Expansion: ~12× increase

CBL/CIPK System:
  Algae: Absent
  Bryophytes: Emerged
  Angiosperms: 10+ copies each

Hypothesis:
  Ca²⁺ signaling expansion enabled:
  - Drought stress response
  - Stomatal regulation
  - Root development
  - Pathogen defense
  
What would support it (to be tested on real genomes):
  1. Massive CPK expansion
  2. Novel CBL/CIPK system
  3. GLR diversification
  4. Correlation with traits
"""
        
        self.trait_display_text.delete(1.0, tk.END)
        self.trait_display_text.insert(tk.END, result)
    
    def plot_copy_number_heatmap(self):
        """Plot copy number heatmap."""
        if len(self.orthology_db) == 0:
            messagebox.showwarning("Warning", "Load orthogroups first")
            return
        
        matrix = self.orthology_db.get_gene_count_matrix()
        
        # Take first 20 orthogroups
        matrix = matrix.head(20)
        
        self.vis_figure.clear()
        ax = self.vis_figure.add_subplot(111)
        
        import seaborn as sns
        sns.heatmap(matrix, cmap='YlOrRd', annot=False,
                   cbar_kws={'label': 'Copy Number'}, ax=ax)
        
        ax.set_xlabel('Species', fontsize=12, fontweight='bold')
        ax.set_ylabel('Gene Family', fontsize=12, fontweight='bold')
        ax.set_title('Gene Copy Number Heatmap', fontsize=14, fontweight='bold')
        
        self.vis_canvas.draw()
        
        # Save
        self.vis_figure.savefig(self.output_dir / "copy_number_heatmap.png", 
                               dpi=150, bbox_inches='tight')
    
    def plot_family_size_dist(self):
        """Plot family size distribution."""
        if len(self.orthology_db) == 0:
            messagebox.showwarning("Warning", "Load orthogroups first")
            return
        
        family_sizes = [og.n_genes for og in self.orthology_db.orthogroups.values()]
        
        self.vis_figure.clear()
        ax = self.vis_figure.add_subplot(111)
        
        GeneFamilyPlotter.plot_family_size_distribution(family_sizes, ax=ax)
        
        self.vis_canvas.draw()
    
    def plot_presence_absence(self):
        """Plot presence/absence matrix."""
        if len(self.orthology_db) == 0:
            messagebox.showwarning("Warning", "Load orthogroups first")
            return
        
        pa_matrix = self.orthology_db.get_presence_absence_matrix()
        pa_matrix = pa_matrix.head(20)
        
        self.vis_figure.clear()
        ax = self.vis_figure.add_subplot(111)
        
        PresenceAbsencePlotter.plot_presence_absence(pa_matrix, ax=ax)
        
        self.vis_canvas.draw()
    
    def plot_trait_correlation(self):
        """Plot trait correlation."""
        # Illustrative example values (src/example_data.py), not results
        cpk = example_counts('CPK')
        cpk_counts = [cpk[sp] for sp in EXAMPLE_DROUGHT_SCORES]
        drought = list(EXAMPLE_DROUGHT_SCORES.values())
        
        TraitCorrelationPlotter.plot_trait_correlation(
            cpk_counts, drought, "Drought Tolerance Score",
            output_path=str(self.output_dir / "trait_correlation.png")
        )
        
        messagebox.showinfo("Saved", "Plot saved to results/trait_correlation.png")
    
    def save_all_plots(self):
        """Save all plots."""
        messagebox.showinfo("Info", "Generate individual plots first, they auto-save")
    
    def generate_report(self):
        """Generate comprehensive report."""
        messagebox.showinfo("Info", "Report generation feature coming soon!")
    
    def export_results(self):
        """Export analysis results."""
        if len(self.genome_db) == 0:
            messagebox.showwarning("Warning", "No data to export")
            return
        
        filename = filedialog.asksaveasfilename(
            title="Export Results",
            defaultextension=".csv",
            filetypes=[("CSV files", "*.csv"), ("All files", "*.*")]
        )
        if filename:
            try:
                df = self.genome_db.to_dataframe()
                df.to_csv(filename, index=False)
                messagebox.showinfo("Success", f"Exported to {Path(filename).name}")
            except Exception as e:
                messagebox.showerror("Error", str(e))
    
    def show_about(self):
        """Show about dialog."""
        about_text = """Calcium Phylogenomics v1.0

Phylogenomic analysis of Ca²⁺ signaling evolution
across 1000+ plant genomes.

Features:
- Genome database management
- Orthology detection (OrthoFinder)
- Gene family evolution analysis
- Expansion/contraction detection
- Trait correlation analysis
- Comprehensive visualization

Author: George (2025)
License: MIT"""
        
        messagebox.showinfo("About", about_text)
    
    def show_workflow(self):
        """Show workflow guide."""
        workflow_text = """WORKFLOW GUIDE

1. GENOME DATABASE
   - Load example database or CSV
   - View species by clade
   - Check database statistics

2. ORTHOLOGY
   - Generate OrthoFinder command
   - Load orthogroup results
   - Identify core/single-copy orthologs
   - View gene count matrix

3. GENE FAMILY EVOLUTION
   - Select Ca²⁺ gene family
   - Analyze copy number evolution
   - Detect expansions
   - Test clade-specific patterns
   - Calculate birth-death rates

4. TRAIT CORRELATION
   - Test gene count vs trait
   - Analyze CPK vs drought
   - Identify land plant innovations

5. VISUALIZATIONS
   - Copy number heatmaps
   - Family size distributions
   - Presence/absence matrices
   - Trait correlations

Expected Workflow:
  1. Load genomes
  2. Run OrthoFinder externally
  3. Load orthogroups
  4. Analyze Ca²⁺ families
  5. Test correlations
  6. Generate plots"""
        
        dialog = tk.Toplevel(self.root)
        dialog.title("Workflow Guide")
        dialog.geometry("500x600")
        
        text_widget = scrolledtext.ScrolledText(dialog, width=60, height=35)
        text_widget.pack(fill=tk.BOTH, expand=True, padx=10, pady=10)
        text_widget.insert(tk.END, workflow_text)
        text_widget.config(state=tk.DISABLED)
    
    def show_gene_families(self):
        """Show Ca2+ gene families."""
        families = Ca2SignalingGenes.get_all_families()
        
        dialog = tk.Toplevel(self.root)
        dialog.title("Ca²⁺ Signaling Gene Families")
        dialog.geometry("600x700")
        
        text_widget = scrolledtext.ScrolledText(dialog, width=70, height=40)
        text_widget.pack(fill=tk.BOTH, expand=True, padx=10, pady=10)
        
        content = "Ca²⁺ SIGNALING GENE FAMILIES\n\n"
        
        for category in ['Channel', 'Pump', 'Sensor', 'Signaling']:
            content += f"{category.upper()}S:\n"
            content += "-" * 60 + "\n"
            
            for fam_id, desc in families.items():
                if Ca2SignalingGenes.get_family_category(fam_id) == category:
                    content += f"  {fam_id}: {desc}\n"
            content += "\n"
        
        text_widget.insert(tk.END, content)
        text_widget.config(state=tk.DISABLED)


def main():
    """Main entry point."""
    root = tk.Tk()
    app = CalciumPhylogenomicsGUI(root)
    root.mainloop()


if __name__ == "__main__":
    main()
