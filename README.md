# Calcium Phylogenomics

**Phylogenomic analysis of Ca²⁺ signaling evolution across 1000+ plant genomes**

## Overview

This project implements large-scale phylogenomic analysis to understand how Ca²⁺ signaling systems evolved across plant diversity.

## Scientific Background

Ca²⁺ signaling is fundamental to plant biology, but how these systems evolved remains unclear. This toolkit enables:

- **Comparative genomics** across 1000+ plant genomes
- **Gene family evolution** analysis (expansions/contractions)
- **Phylogenetic patterns** of Ca²⁺ components
- **Trait correlations** (land adaptation, stress tolerance)
- **Network evolution** reconstruction

## Key Questions Addressed

1. When did specific Ca²⁺ signaling components arise?
2. Which families expanded during land colonization?
3. How do Ca²⁺ systems correlate with plant traits?
4. What networks were lost in Chlamydomonas?
5. Which components are clade-specific innovations?

## Features

### Core Capabilities

- **Genome Database Management**: Track 1000+ plant species
- **Orthology Detection**: OrthoFinder integration
- **Gene Family Analysis**: Expansion/contraction detection
- **Phylogenetic Analysis**: Tree-based evolution patterns
- **Trait Correlation**: Link genes to phenotypes
- **Comprehensive Visualization**: Heatmaps, trees, correlations

### Ca²⁺ Signaling Components

Built-in analysis for major gene families:

**Channels**:
- GLR (Glutamate receptor-like)
- CNGC (Cyclic nucleotide-gated)
- TPC1 (Two-pore channel)
- Piezo (Mechanosensitive)
- MCA, Annexin, OSC

**Pumps**:
- ACA (Auto-inhibited Ca²⁺-ATPase)
- ECA (ER-type Ca²⁺-ATPase)
- CAX (Cation exchanger)

**Sensors**:
- CaM (Calmodulin)
- CML (Calmodulin-like)
- CPK (Ca²⁺-dependent kinase)
- CBL, CIPK

**Signaling**:
- PLC, PI4K, PIP5K, NPC

## Installation

```bash
cd calcium_phylogenomics
pip install -r requirements.txt
```

### Dependencies

- Python 3.7+
- numpy, scipy, pandas
- matplotlib, seaborn
- biopython
- ete3 (phylogenetics)
- scikit-learn

### External Tools (Optional)

- **OrthoFinder**: Ortholog detection (recommended)
- **BLAST+**: Sequence similarity
- **MAFFT**: Multiple alignment
- **IQ-TREE**: Phylogenetic inference

## Quick Start

### Load Example Data

```python
from genome_data import create_example_database

# Create database with 7 representative species
db = create_example_database()

# Covers major plant clades:
# - Chlorophyta (green algae)
# - Bryophytes (liverworts)
# - Lycophytes (spike moss)
# - Gymnosperms (conifers)
# - Angiosperms (flowering plants)

print(f"Loaded {len(db)} species")
```

### Analyze Gene Family Evolution

```python
from gene_family_evolution import GeneFamilyProfile, ExpansionContractionAnalyzer

# CPK family across species
cpk_counts = {
    'CHLRE': 2,   # Chlamydomonas
    'MARPO': 15,  # Marchantia (liverwort)
    'ARATH': 34,  # Arabidopsis
    'ORYSA': 31   # Rice
}

profile = GeneFamilyProfile(
    family_id="CPK",
    family_name="Calcium-dependent protein kinase",
    copy_numbers=cpk_counts
)

# Detect expansions
analyzer = ExpansionContractionAnalyzer()
expansions = analyzer.detect_expansions(cpk_counts, ancestral_count=2)

for species, count in expansions:
    print(f"{species}: {count} copies (expanded)")
```

### Visualize Results

```python
from visualization import GeneFamilyPlotter
import pandas as pd

# Create copy number matrix
families = ['CPK', 'CBL', 'CIPK', 'CML', 'GLR']
species = ['CHLRE', 'MARPO', 'ARATH', 'ORYSA']

# (In practice, load from OrthoFinder results)
count_matrix = pd.DataFrame(...)

# Plot heatmap
GeneFamilyPlotter.plot_copy_number_heatmap(
    count_matrix,
    output_path="copy_numbers.png"
)
```

## Web interface

![Expansion page](docs/img/expansion.png)

A browser version of the toolkit's analyses: load a copy-number table (CSV/TSV, one row per species) or an OrthoFinder
`Orthogroups.tsv`, then explore expansion/contraction and clade tests, birth-death rates, trait correlation, functional
enrichment and copy-number plots. The built-in example dataset is **illustrative, not results** and is labelled so on
every page.

- **Static site** (GitHub Pages): https://gddickinson.github.io/calcium_phylogenomics/ - the analyses run in your browser
  in a JavaScript port (`web/static/cp_engine.js`, `cp_stats.js`) that the tests check against the Python code and scipy
  (`tests/fixtures/engine_fixture.json`). Your data stay in your browser.
- **Run the web app locally** (analyses run in Python):

```bash
pip install -r requirements-web.txt
python run_web.py            # http://127.0.0.1:8207
```

| Trait correlation | Plots | Data |
|---|---|---|
| ![Traits](docs/img/traits.png) | ![Plots](docs/img/plots.png) | ![Data](docs/img/data.png) |

Tests: `python -m pytest -q tests` (includes `tests/test_web.py`) and `node web/static/cp_engine.test.mjs`.
Regenerate the JS-vs-Python fixture with `python scripts/make_engine_fixture.py`.

## Project Structure

```
calcium_phylogenomics/
├── src/
│   ├── genome_data.py           # Species and genome management
│   ├── orthology.py             # Ortholog detection
│   ├── gene_family_evolution.py # Expansion/contraction analysis
│   ├── visualization.py         # Plotting tools
│   └── gui_app.py               # GUI interface
├── data/                        # Genome/proteome data
├── orthologs/                   # OrthoFinder results
├── trees/                       # Phylogenetic trees
├── results/                     # Analysis outputs
├── requirements.txt             # Dependencies
└── README.md                    # This file
```

## Workflow

### Phase 1: Data Collection

**Input**: Plant proteomes from 1000+ species

**Sources**:
- Phytozome (https://phytozome.jgi.doe.gov/)
- PLAZA (https://bioinformatics.psb.ugent.be/plaza/)
- 1KP Project (https://sites.google.com/a/ualberta.ca/onekp/)
- NCBI RefSeq

**Taxonomic sampling**:
- Green algae (Chlorophyta): 50+ species
- Charophyta: 20+ species  
- Bryophytes: 50+ species
- Lycophytes: 10+ species
- Ferns: 30+ species
- Gymnosperms: 30+ species
- Angiosperms: 800+ species

### Phase 2: Orthology Detection

**Tool**: OrthoFinder

```bash
# Prepare proteomes
mkdir proteomes
# Copy all .fasta files to proteomes/

# Run OrthoFinder
orthofinder -f proteomes/ -o results/ -t 32

# Outputs:
# - Orthogroups.tsv (gene families)
# - Orthogroups_SingleCopyOrthologs.txt
# - Species_Tree/ (phylogenetic tree)
```

**Expected**: ~20,000-30,000 orthogroups

### Phase 3: Ca²⁺ Gene Family Identification

**Strategy**:
1. Use Arabidopsis Ca²⁺ genes as queries
2. Find corresponding orthogroups
3. Extract copy numbers per species

**Key families**:
- CPK: 34 in Arabidopsis → track across all species
- CBL: 10 in Arabidopsis
- CIPK: 26 in Arabidopsis
- GLR: 20 in Arabidopsis
- CNGC: 20 in Arabidopsis

### Phase 4: Evolutionary Analysis

**Analyses**:

1. **Expansion/Contraction**
   - Identify lineage-specific expansions
   - Statistical tests (Mann-Whitney U)
   - Birth-death rate estimation

2. **Phylogenetic Patterns**
   - Map onto species tree
   - Identify gain/loss events
   - Reconstruct ancestral states

3. **Functional Enrichment**
   - Which categories expanded?
   - Channel vs sensor vs pump evolution
   - Clade-specific patterns

4. **Trait Correlations**
   - Land adaptation
   - Stress tolerance
   - Developmental complexity
   - Genome size

### Phase 5: Network Evolution

**Questions**:
- Did Ca²⁺ channels and sensors co-expand?
- Are signaling modules conserved?
- Network rewiring events?

**Methods**:
- Co-evolution analysis
- Module detection
- Network comparison

## Hypotheses to test (not results)

> **Status:** this repository is a toolkit; no genome-scale analysis has been run with it yet. The patterns and
> numbers in this section are *expectations and hypotheses* drawn from the literature and the project plan, not
> findings of this project.

### Overall Patterns

Expected scale from 1000+ plant genomes:
- **Total orthogroups**: 25,000-30,000
- **Ca²⁺ families analyzed**: 30-40 major families
- **Single-copy orthologs**: 2,000-3,000 (for phylogeny)

### Ca²⁺ Signaling Evolution

**Hypothesised patterns** (to be tested):

1. **Land colonization** (450 MYA):
   - Massive CPK expansion (2 → 30+ copies)
   - GLR diversification
   - New pump families

2. **Angiosperm radiation** (140 MYA):
   - Further CPK expansion
   - CBL/CIPK system emergence
   - Specialization of channels

3. **Clade-specific**:
   - Monocot-specific GLR subfamilies
   - Eudicot CPK clades
   - Bryophyte innovations

4. **Chlamydomonas losses**:
   - Reduced CPK (2 vs 30+ in land plants)
   - Simplified signaling
   - Compensatory mechanisms?

### Trait Correlations

**Hypotheses to test**:
- CPK count correlates with drought tolerance
- GLR diversity correlates with root complexity
- CBL/CIPK correlates with ion homeostasis

## Illustrative example output (not results)

> The output below is a *mock-up* of what a finished analysis report could look like. Its numbers (copy numbers,
> p-value, birth rate, the drought correlation) are illustrative placeholders, not computed results. The runnable
> example (`examples/example_workflow.py`, the GUI demo and the web app) uses the hand-typed illustrative values in
> `src/example_data.py`.

### Gene Family Summary

```
CPK Family Evolution:
├── Chlorophyta: 2 copies (ancestral)
├── Bryophytes: 15 copies (+650% expansion)
├── Lycophytes: 20 copies
├── Gymnosperms: 25 copies
└── Angiosperms: 30-40 copies (lineage-specific)

Statistical test: p < 0.001 for land plant expansion
Birth rate: 0.15 genes/MY
Trait correlation: r=0.72 with drought tolerance (p<0.01)
```

### Clade-Specific Innovations

```
Angiosperm-specific:
- CBL10 (unique to flowering plants)
- CIPK24/25 (salinity adaptation)
- GLR3.5-3.7 (pollen tube guidance)

Lost in Chlamydomonas:
- CPK3/4/5/6 clades
- CBL/CIPK system
- Multiple GLR subfamilies
```

## Visualization Outputs

The toolkit generates:

1. **Heatmaps**: Gene copy numbers across species
2. **Phylogenetic trees**: With mapped expansions
3. **Correlation plots**: Genes vs traits
4. **Presence/absence**: Binary patterns
5. **Network diagrams**: Co-evolution patterns

## Computational Resources

- **Orthology (OrthoFinder)**: 500-1000 CPU-hours for 1000 genomes
- **Phylogenetics**: 100-200 CPU-hours
- **Analysis**: 10-50 CPU-hours
- **Total**: 1-2 weeks on HPC cluster (32-64 cores)


## License

MIT License - Free for academic and commercial use

## Acknowledgments

Methods based on:
- OrthoFinder (Emms & Kelly 2019)
- 1000 Plants (1KP) Initiative
- Phytozome database
- Plant Ca²⁺ signaling literature




---
*Built with AI assistance from [Claude (Anthropic)](https://claude.com/).*
