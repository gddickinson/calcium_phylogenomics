# Calcium Phylogenomics - Quick Start

## Installation (5 minutes)

```bash
cd calcium_phylogenomics
pip install -r requirements.txt
```

## Quick Demo (10 minutes)

### Run Example Workflow

```bash
python examples/example_workflow.py
```

This analyzes **CPK family evolution** across 7 representative species and demonstrates:
- Expansion detection
- Clade-specific patterns
- Evolutionary rates
- Trait correlations
- Visualization

### Expected Output

```
===============================================================================
CPK FAMILY EVOLUTION ANALYSIS
===============================================================================

[Step 1] Loading Genome Database
--------------------------------------------------------------------------------
✓ Loaded 7 species

Species:
  species_id             scientific_name              clade
0      CHLRE   Chlamydomonas reinhardtii        Chlorophyta
1      MARPO       Marchantia polymorpha         Bryophytes
2      SELMO  Selaginella moellendorffii         Lycophytes
3      PICAB                 Picea abies        Gymnosperms
4      AMBTR        Amborella trichopoda  Basal_Angiosperms
5      ORYSA                Oryza sativa           Monocots
6      ARATH        Arabidopsis thaliana           Eudicots

[Step 2] CPK Gene Family Profiling
--------------------------------------------------------------------------------
✓ CPK Family Profile:
  Mean copy number: 21.9
  Variance: 111.5
  Maximum: ARATH with 34 copies
  Expansion score: 1.56

[Step 3] Expansion Detection
--------------------------------------------------------------------------------
✓ Detected 6 expanded lineages:
  MARPO: 15 copies (7.5× expansion)
  SELMO: 18 copies (9.0× expansion)
  PICAB: 25 copies (12.5× expansion)
  AMBTR: 28 copies (14.0× expansion)
  ORYSA: 31 copies (15.5× expansion)
  ARATH: 34 copies (17.0× expansion)

[Step 4] Clade-Specific Patterns
--------------------------------------------------------------------------------
✓ Eudicot Expansion Test:
  Mean in Eudicots: 34.0
  Mean outside: 18.3
  P-value: 0.0833
  Significant: False
  Fold-change: 1.85×

✓ Land Plant vs Algae:
  Land plants: 23.5 ± 6.9 copies
  Algae: 2 copies
  Expansion: 11.8× at land colonization

[Step 5] Evolutionary Rates
--------------------------------------------------------------------------------
✓ Birth-Death Model:
  Birth rate: 0.211 genes/substitution
  Death rate: 0.000 genes/substitution
  Net rate: 0.211 genes/substitution
  Total change: 111 genes

[Step 6] Trait Correlation Analysis
--------------------------------------------------------------------------------
✓ CPK Count vs Drought Tolerance:
  Correlation (r): 0.723
  P-value: 0.0661
  Significant: False

[Step 7] Generating Visualizations
--------------------------------------------------------------------------------
✓ Saved: cpk_drought_correlation.png

===============================================================================
SUMMARY
===============================================================================

CPK Family Evolution:

Ancestral State (Chlorophyta): 2 copies
Land Plant Expansion: 11.8× increase
Peak Diversity (Eudicots): 34 copies

Key Findings:
1. Massive expansion during land colonization
2. Continued diversification in angiosperms
3. Strong correlation with drought tolerance (r=0.72)
4. Positive birth rate (0.211 genes/unit)

Evolutionary Interpretation:
CPKs expanded dramatically as plants colonized land, likely
facilitating adaptation to terrestrial stresses including
drought, temperature fluctuations, and pathogen defense.
```

## Test Individual Modules

```bash
# Test genome database
python src/genome_data.py

# Test orthology
python src/orthology.py

# Test gene family evolution
python src/gene_family_evolution.py

# Test visualization
python src/visualization.py
```

## Use in Your Analysis

### 1. Load Your Genome Database

```python
from genome_data import GenomeDatabase, Species

db = GenomeDatabase()

# Add species from CSV
db.load_from_csv("my_species.csv")

# Or add manually
species = Species(
    species_id="SPECODE",
    scientific_name="Species name",
    clade="Eudicots",
    n_genes=30000
)
db.add_species(species)
```

### 2. Load OrthoFinder Results

```python
from orthology import OrthoFinderInterface, OrthologyDatabase

# Parse OrthoFinder output
orthogroups = OrthoFinderInterface.parse_orthogroups(
    "path/to/Orthogroups.tsv"
)

# Build database
db = OrthologyDatabase()
for og in orthogroups:
    db.add_orthogroup(og)

# Get gene count matrix
count_matrix = db.get_gene_count_matrix()
```

### 3. Analyze Gene Family

```python
from gene_family_evolution import GeneFamilyProfile

# Define copy numbers
cpk_counts = {
    'SPECIES1': 10,
    'SPECIES2': 34,
    'SPECIES3': 28,
    # ... more species
}

profile = GeneFamilyProfile(
    family_id="CPK",
    family_name="Calcium-dependent protein kinase",
    copy_numbers=cpk_counts
)

print(f"Mean: {profile.mean_copy_number}")
print(f"Expansion score: {profile.get_expansion_score()}")
```

### 4. Detect Expansions

```python
from gene_family_evolution import ExpansionContractionAnalyzer

analyzer = ExpansionContractionAnalyzer()

expansions = analyzer.detect_expansions(
    cpk_counts,
    ancestral_count=2,
    fold_change_threshold=2.0
)

for species, count in expansions:
    print(f"{species}: {count} copies")
```

### 5. Visualize Results

```python
from visualization import GeneFamilyPlotter
import pandas as pd

# Create count matrix
count_matrix = pd.DataFrame(...)

# Plot heatmap
GeneFamilyPlotter.plot_copy_number_heatmap(
    count_matrix,
    output_path="heatmap.png"
)
```

## Workflow for 1000+ Genomes

### Step 1: Prepare Proteomes

```bash
# Organize proteomes
mkdir proteomes
# Copy all .fasta files to proteomes/
```

### Step 2: Run OrthoFinder

```bash
orthofinder -f proteomes/ -o results/ -t 32

# Output:
# - results/Orthogroups/Orthogroups.tsv
# - results/Species_Tree/SpeciesTree_rooted.txt
```

### Step 3: Identify Ca²⁺ Families

```python
from genome_data import Ca2SignalingGenes

families = Ca2SignalingGenes.get_all_families()

for family_id, description in families.items():
    # Find orthogroup containing Arabidopsis genes
    # Extract copy numbers across all species
    # Analyze evolution
    pass
```

### Step 4: Analyze Each Family

```python
for family_id in families:
    # Get copy numbers
    copy_numbers = extract_from_orthogroups(family_id)
    
    # Create profile
    profile = GeneFamilyProfile(family_id, ..., copy_numbers)
    
    # Detect expansions
    expansions = analyzer.detect_expansions(copy_numbers)
    
    # Test clade-specific patterns
    # Calculate rates
    # Correlate with traits
```

### Step 5: Integrate and Visualize

```python
# Create summary heatmap
GeneFamilyPlotter.plot_copy_number_heatmap(all_families_matrix)

# Analyze correlations
# Generate reports
# Export results
```

## Output Files

After running analyses, check:

- `results/` - Analysis outputs
- `*.png` - Visualization plots
- `*.csv` - Data tables
- `*.txt` - Summary statistics

## Tips

1. **Start small**: Use example data first
2. **Test modules**: Run individual tests
3. **Scale gradually**: 10 → 100 → 1000 genomes
4. **Use HPC**: OrthoFinder needs serious compute
5. **Modular**: Each analysis can run independently

## Troubleshooting

**Import errors**:
```bash
pip install -r requirements.txt
```

**Module not found**:
```bash
export PYTHONPATH="${PYTHONPATH}:/path/to/calcium_phylogenomics/src"
```

**OrthoFinder not found**:
```bash
# Install from https://github.com/davidemms/OrthoFinder
conda install -c bioconda orthofinder
```

## Next Steps

1. Run example workflow
2. Test with your data
3. Scale to full genome set
4. Integrate with other analyses
5. Publish results!

---

**Happy phylogenomic analysis!** 🌱🔬🧬
