"""Reference data and the illustrative demo dataset for the web interface.

Everything here comes from the toolkit's own code: the Ca2+ family catalogue and clade helpers in src/genome_data.py,
the example species database (create_example_database) and the illustrative example values in src/example_data.py.

Dataset JSON (shared with the browser, see static/cp_dataset.js):
    {"name", "source": "demo"|"user", "species": [ids in row order], "clade": {id: clade},
     "families": {family: {id: copies}}, "numeric": {column: {id: value}}}
A species with no value for a column is simply absent from that column's mapping (missing, not zero).
"""
import sys
from pathlib import Path

SRC = Path(__file__).resolve().parent.parent / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

import example_data as ex  # noqa: E402
from genome_data import Ca2SignalingGenes, TaxonomyHelper, create_example_database  # noqa: E402

DEMO_NOTE = ("Illustrative, not results: the toolkit's hand-typed example values (src/example_data.py) and "
             "example species database (create_example_database), meant only to show how the analyses work.")


def reference() -> dict:
    """Ca2+ family catalogue, clade helpers and the example species database."""
    cats = [("Channel", Ca2SignalingGenes.CHANNELS), ("Pump", Ca2SignalingGenes.PUMPS),
            ("Sensor", Ca2SignalingGenes.SENSORS), ("Signaling", Ca2SignalingGenes.SIGNALING)]
    families = [{"id": fid, "name": name, "category": cat} for cat, fams in cats for fid, name in fams.items()]
    clades = list(TaxonomyHelper.CLADES)
    db = create_example_database()
    species = [{"id": s.species_id, "scientific_name": s.scientific_name, "common_name": s.common_name,
                "clade": s.clade, "family": s.family, "n_genes": s.n_genes, "genome_size_mb": s.genome_size_mb,
                "traits": {k: v for k, v in s.traits.items()}} for s in db]
    return {
        "families": families,
        "categories": {cat: list(fams) for cat, fams in cats},
        "clades": [{"name": c, "genera": TaxonomyHelper.CLADES[c], "land_plant": TaxonomyHelper.is_land_plant(c),
                    "angiosperm": TaxonomyHelper.is_angiosperm(c)} for c in clades],
        "land_plant_clades": [c for c in clades if TaxonomyHelper.is_land_plant(c)],
        "angiosperm_clades": [c for c in clades if TaxonomyHelper.is_angiosperm(c)],
        "example_species": species,
    }


def demo_dataset() -> dict:
    """The illustrative demo dataset, built from the example database and src/example_data.py."""
    db = create_example_database()
    species = [s.species_id for s in db]
    numeric = {
        "branch_length": dict(ex.EXAMPLE_BRANCH_LENGTHS),
        "trait_drought_score": dict(ex.EXAMPLE_DROUGHT_SCORES),
        "trait_genome_size_mb": {s.species_id: s.genome_size_mb for s in db if s.genome_size_mb is not None},
        "trait_n_genes": {s.species_id: s.n_genes for s in db if s.n_genes is not None},
    }
    return {
        "name": "Illustrative example (CPK, CBL; 7 species)",
        "source": "demo",
        "species": species,
        "clade": {s.species_id: s.clade for s in db if s.clade},
        "families": {f: dict(c) for f, c in ex.EXAMPLE_COPY_NUMBERS.items()},
        "numeric": numeric,
    }


def to_csv(ds: dict) -> str:
    """Dataset -> CSV text in the format the Data page reads (blank cell = missing)."""
    numeric = list(ds["numeric"])
    fams = list(ds["families"])
    header = ["species", "clade"] + numeric + fams
    lines = [",".join(header)]
    for sp in ds["species"]:
        row = [sp, ds["clade"].get(sp, "")]
        for col in numeric:
            v = ds["numeric"][col].get(sp)
            row.append("" if v is None else repr(v) if isinstance(v, float) else str(v))
        for f in fams:
            v = ds["families"][f].get(sp)
            row.append("" if v is None else str(v))
        lines.append(",".join(row))
    return "\n".join(lines) + "\n"


def demo() -> dict:
    """Demo payload for the browser: the dataset, its CSV text, suggested parameters and the provenance note."""
    ds = demo_dataset()
    return {
        "dataset": ds,
        "csv": to_csv(ds),
        "note": DEMO_NOTE,
        "params": {"family": "CPK", "ancestral_count": ex.EXAMPLE_ANCESTRAL_COUNT, "fold_change_threshold": 2.0,
                   "grouping": "angiosperm", "time_column": "branch_length", "trait": "trait_drought_score"},
        "enrichment": ex.EXAMPLE_ENRICHMENT,
    }
