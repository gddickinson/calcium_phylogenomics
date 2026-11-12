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
    gui_app.py           -- Tkinter GUI (CalciumPhylogenomicsGUI)  [1063 lines: over the 500-line budget]
    example_data.py      -- ILLUSTRATIVE demo values (not results): EXAMPLE_COPY_NUMBERS (CPK, CBL),
                            EXAMPLE_ANCESTRAL_COUNT, EXAMPLE_BRANCH_LENGTHS, EXAMPLE_DROUGHT_SCORES,
                            EXAMPLE_ENRICHMENT, example_counts()
  web/                   -- Web interface (FastAPI app + static front end; see "Web interface" below)
  run_web.py             -- Starts the web app on http://127.0.0.1:8207
  requirements-web.txt   -- Pinned web/test dependencies
  scripts/
    build_static.py      -- Exports the static GitHub Pages site (site/)
    screenshots.py       -- Playwright smoke test + README screenshots (docs/img/)
    make_engine_fixture.py -- Writes tests/fixtures/engine_fixture.json (Python results the JS port must match)
  .github/workflows/pages.yml -- Builds and publishes the static site on push to main
  examples/
    example_workflow.py  -- Complete CPK analysis workflow demo
  tests/
    test_genome_data.py  -- Tests for Species, GenomeDatabase, TaxonomyHelper, GeneFamily
    test_gene_family_evolution.py -- Tests for expansion detection, profiles, rates
    test_rates_and_enrichment_fixes.py -- Regression tests: birth-death split, enrichment universe
    test_gui_example_family.py -- GUI regression tests (need a display; skipped without one)
    test_packaging.py    -- pyproject build backend and module list
    test_web.py          -- Web API, static build, JS-vs-Python fixture, node engine test
    fixtures/engine_fixture.json -- Python results for the JS port (cp_engine.test.mjs)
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
- `gui_app.py` -- imports from genome_data, gene_family_evolution, visualization, example_data
- `example_data.py` -- standalone (no imports)

## Web interface (`web/`)

- `web/app.py` -- FastAPI routes: GET /api/info, /api/reference, /api/demo (exported to the static site via
  STATIC_ENDPOINTS); POST /api/analyze, /api/enrichment, /api/orthogroups (Python analyses)
- `web/analysis.py` -- analyze(dataset, params), enrichment(), orthogroups(): call gene_family_evolution,
  orthology and scipy.stats.pearsonr / numpy.polyfit; clean() makes results JSON-safe
- `web/reference.py` -- reference() (Ca2SignalingGenes, TaxonomyHelper, create_example_database) and
  demo_dataset()/demo() (the illustrative dataset from example_data); dataset JSON format documented here
- `web/static/` -- front end (no build step): `core.js` (kit router/helpers), `main.js` (page registry),
  `static_api.js` (static-site answers), `cp_stats.js` (Mann-Whitney, Fisher, Pearson, polyfit ports of scipy/numpy),
  `cp_engine.js` (JS port of web/analysis.py), `cp_dataset.js` (table parser, orthogroups -> table, current dataset),
  `cp_ui.js` (shared page helpers, illustrative banner), `cp_charts.js` (SVG charts), pages `home.js`, `data.js`,
  `expansion.js`, `rates.js`, `traits.js`, `enrichment.js`, `plots.js`, `reference.js`, `about.js`;
  `cp_engine.test.mjs` (node test against tests/fixtures/engine_fixture.json)
