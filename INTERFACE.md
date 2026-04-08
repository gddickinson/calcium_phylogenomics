# Calcium Phylogenomics Interface Map

## Project Structure

```
calcium_phylogenomics/
  launch_gui.py          -- GUI launcher script
  requirements.txt       -- Pinned Python dependencies
  pyproject.toml         -- Package metadata and build config
  src/                   -- Main package
    __init__.py          -- Package init (imports all modules)
    genome_data.py       -- Species, GenomeDatabase, TaxonomyHelper, Ca2SignalingGenes,
                            GeneFamily, create_example_database()
    orthology.py         -- OrthologGroup, OrthologyDatabase, OrthoFinderRunner
    gene_family_evolution.py -- GeneFamilyProfile, ExpansionContractionAnalyzer,
                               CladSpecificAnalyzer, FunctionalEnrichmentAnalyzer,
                               EvolutionaryRateAnalyzer
    visualization.py     -- PhylogeneticTreePlotter, GeneFamilyPlotter,
                            TraitCorrelationPlotter
    gui_app.py           -- Tkinter GUI (CalciumPhylogenomicsGUI)
  examples/
    example_workflow.py  -- Complete CPK analysis workflow demo
  tests/
    test_genome_data.py  -- Tests for Species, GenomeDatabase, TaxonomyHelper, GeneFamily
    test_gene_family_evolution.py -- Tests for expansion detection, profiles, rates
```

## Key Entry Points

- `python launch_gui.py` -- Start the GUI
- `python examples/example_workflow.py` -- Run the example analysis
- `src.genome_data.create_example_database()` -- Get a pre-built species database
- `src.gene_family_evolution.ExpansionContractionAnalyzer` -- Detect expansions/contractions
- `src.visualization.TraitCorrelationPlotter` -- Plot trait correlations

## Module Dependencies

- `genome_data.py` -- standalone (numpy, pandas)
- `orthology.py` -- standalone (subprocess for OrthoFinder)
- `gene_family_evolution.py` -- standalone (numpy, pandas, scipy)
- `visualization.py` -- standalone (matplotlib, seaborn)
- `gui_app.py` -- imports from genome_data, gene_family_evolution, visualization
