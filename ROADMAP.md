# Calcium Phylogenomics -- Roadmap

## Current State
A phylogenomic analysis toolkit for studying Ca2+ signaling evolution across plant genomes. Has a clean `src/` package with five modules (`genome_data.py`, `orthology.py`, `gene_family_evolution.py`, `visualization.py`, `gui_app.py`), a launcher script, example workflow, and `requirements.txt`. Covers genome database management, orthology detection (OrthoFinder integration), gene family expansion/contraction analysis, and visualization. The project is research-oriented with ambitious scope (1000+ genomes) but likely has limited real-data testing.

## Short-term Improvements
- [x] Add unit tests for `gene_family_evolution.py` -- test expansion detection, statistical tests with synthetic copy number data
- [x] Add tests for `genome_data.py` -- verify example database creation and species data integrity
- [ ] Add input validation in `orthology.py` for OrthoFinder result parsing -- handle missing files, malformed TSVs
- [ ] Add type hints throughout all `src/` modules
- [ ] Create sample data in `data/` for testing without running full OrthoFinder pipelines
- [ ] Document the GUI features in a quickstart with screenshots
- [ ] Add progress bars in `gui_app.py` for long-running analyses

## Feature Enhancements
- [ ] Add ancestral state reconstruction using parsimony or ML methods on the species tree
- [ ] Implement dN/dS calculation for detecting selection pressure on Ca2+ gene families
- [ ] Add phylogenetic tree annotation with gene copy numbers (heatmap on tree tips)
- [ ] Support importing OrthoFinder results directly via the GUI
- [ ] Add statistical comparison between user-defined species groups (e.g., monocots vs eudicots)
- [ ] Implement co-evolution analysis -- detect correlated expansion/contraction of gene pairs
- [ ] Add support for CAFE (Computational Analysis of gene Family Evolution) tool integration
- [ ] Create interactive phylogenetic trees with Plotly or Bokeh

## Long-term Vision
- [ ] Build a web database of pre-computed Ca2+ gene family data across sequenced plant genomes
- [ ] Add HPC integration for running OrthoFinder on large datasets via SLURM/PBS
- [ ] Implement synteny analysis to distinguish tandem duplicates from WGD-derived paralogs
- [ ] Create Jupyter notebook tutorials for reproducible phylogenomic analyses
- [ ] Publish as a companion tool to a research paper
- [ ] Add integration with Phytozome and PLAZA APIs for automated genome retrieval

## Technical Debt
- [ ] `gui_app.py` likely handles both GUI and analysis logic -- separate into controller and view
- [x] `examples/example_workflow.py` may use hardcoded paths -- make it portable
- [x] `results/` directory may contain stale output -- add to `.gitignore`
- [x] No `setup.py` or `pyproject.toml` for package installation
- [ ] The `orthology.py` module assumes OrthoFinder is installed -- needs graceful fallback or clear error
- [ ] Missing CI/CD and linting configuration
