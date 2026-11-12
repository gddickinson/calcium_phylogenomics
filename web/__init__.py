"""Web interface for Calcium Phylogenomics (FastAPI + plain ES-module front end).

- app.py: routes under /api and STATIC_ENDPOINTS for the static GitHub Pages export
- analysis.py: runs the toolkit's analyses (src/gene_family_evolution.py, orthology.py) on a JSON dataset
- reference.py: reference data from src/genome_data.py and the illustrative demo dataset (src/example_data.py)
- static/: the front end (pages, the JS port of the analyses in cp_stats.js / cp_engine.js, dataset parsing)
"""
