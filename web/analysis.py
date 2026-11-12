"""Run the toolkit's own analyses on a dataset sent by the browser (format: see web/reference.py).

All numbers come from src/gene_family_evolution.py (GeneFamilyProfile, ExpansionContractionAnalyzer,
CladSpecificAnalyzer, EvolutionaryRateAnalyzer, FunctionalEnrichmentAnalyzer), src/orthology.py (Orthogroups.tsv
parsing) and scipy.stats.pearsonr / numpy.polyfit as used by the toolkit's trait-correlation plot. The JS port
(static/cp_engine.js) is checked against this module through tests/fixtures/engine_fixture.json.
"""
import math
import os
import tempfile
import warnings

import numpy as np
from scipy.stats import pearsonr

import web.reference  # noqa: F401  (puts src/ on sys.path)
from gene_family_evolution import (CladSpecificAnalyzer, EvolutionaryRateAnalyzer,  # noqa: E402
                                   ExpansionContractionAnalyzer, FunctionalEnrichmentAnalyzer,
                                   GeneFamilyProfile)
from genome_data import TaxonomyHelper  # noqa: E402
from orthology import OrthoFinderInterface, OrthologyDatabase  # noqa: E402

GROUPINGS = {
    "clade": None,
    "land_plant": (TaxonomyHelper.is_land_plant, "Land plants", "Not land plants"),
    "angiosperm": (TaxonomyHelper.is_angiosperm, "Angiosperms", "Not angiosperms"),
}


def clean(v):
    """numpy -> Python; NaN -> None; +/-inf -> 'inf'/'-inf' (JSON has no NaN/inf)."""
    if isinstance(v, dict):
        return {str(k): clean(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [clean(x) for x in v]
    if isinstance(v, (np.bool_, bool)):
        return bool(v)
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (float, np.floating)):
        f = float(v)
        if math.isnan(f):
            return None
        if math.isinf(f):
            return "inf" if f > 0 else "-inf"
        return f
    return v


def group_map(ds: dict, grouping: str) -> dict:
    """species -> group label for the clade tests ('clade', or land plant / angiosperm vs the rest)."""
    if grouping not in GROUPINGS:
        raise ValueError(f"unknown grouping {grouping!r}")
    rule = GROUPINGS[grouping]
    out = {}
    for sp in ds["species"]:
        clade = ds["clade"].get(sp)
        if not clade:
            continue
        out[sp] = clade if rule is None else (rule[1] if rule[0](clade) else rule[2])
    return out


def family_counts(ds: dict, family: str) -> dict:
    if family not in ds["families"]:
        raise ValueError(f"family {family!r} is not in the dataset")
    col = ds["families"][family]
    return {sp: int(col[sp]) for sp in ds["species"] if sp in col}


def trait_correlation(counts: dict, trait: dict) -> dict:
    """Pearson r (scipy) and the least-squares line (numpy.polyfit, drawn when n > 2, as the toolkit's plot does)."""
    pts = [(sp, counts[sp], float(trait[sp])) for sp in counts if sp in trait]
    res = {"n": len(pts), "points": pts, "r": None, "p_value": None, "slope": None, "intercept": None}
    if len(pts) < 2:
        return res
    x = [p[1] for p in pts]
    y = [p[2] for p in pts]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r, p = pearsonr(x, y)
        res["r"], res["p_value"] = float(r), float(p)
        if len(pts) > 2 and len(set(x)) > 1:
            slope, intercept = np.polyfit(x, y, 1)
            res["slope"], res["intercept"] = float(slope), float(intercept)
    return res


def analyze(ds: dict, params: dict) -> dict:
    """All per-family analyses for one family of the dataset."""
    family = params["family"]
    anc = int(params.get("ancestral_count", 1))
    fold = float(params.get("fold_change_threshold", 2.0))
    counts = family_counts(ds, family)
    if not counts:
        raise ValueError(f"family {family!r} has no copy numbers")
    profile = GeneFamilyProfile(family_id=family, family_name=family, copy_numbers=counts)
    max_sp, max_n = profile.get_max_copy_number()
    eca = ExpansionContractionAnalyzer
    groups = group_map(ds, params.get("grouping", "clade"))
    labels = list(dict.fromkeys(groups[sp] for sp in counts if sp in groups))
    tests = []
    for label in labels:
        t = CladSpecificAnalyzer.test_clade_expansion(counts, groups, label)
        t["n_in"] = sum(1 for sp in counts if groups.get(sp) == label)
        t["n_out"] = sum(1 for sp in counts if sp in groups and groups[sp] != label)
        tests.append(t)
    out = {
        "family": family,
        "counts": [[sp, n] for sp, n in counts.items()],
        "profile": {"n": len(counts), "mean": profile.mean_copy_number, "variance": profile.variance,
                    "max_species": max_sp, "max_count": max_n, "expansion_score": profile.get_expansion_score()},
        "expansions": eca.detect_expansions(counts, ancestral_count=anc, fold_change_threshold=fold),
        "contractions": eca.detect_contractions(counts, ancestral_count=anc),
        "groups": groups,
        "clade_tests": tests,
        "rates": None,
        "trait": None,
    }
    tcol = params.get("time_column")
    if tcol:
        times = ds["numeric"].get(tcol)
        if times is None:
            raise ValueError(f"column {tcol!r} is not in the dataset")
        times = {sp: float(v) for sp, v in times.items()}
        out["rates"] = {
            "time_column": tcol,
            "per_species": eca.calculate_expansion_rate(counts, times, ancestral_count=anc),
            "birth_death": EvolutionaryRateAnalyzer.calculate_birth_death_rates(counts, times, ancestral_count=anc),
        }
    trait = params.get("trait")
    if trait:
        if trait not in ds["numeric"]:
            raise ValueError(f"column {trait!r} is not in the dataset")
        out["trait"] = {"name": trait, **trait_correlation(counts, ds["numeric"][trait])}
    return clean(out)


def enrichment(expanded: list, all_families: list, categories: dict) -> list:
    """Fisher's exact test per category (FunctionalEnrichmentAnalyzer.test_enrichment)."""
    if not categories:
        raise ValueError("give at least one category")
    df = FunctionalEnrichmentAnalyzer.test_enrichment(expanded, all_families, categories)
    return clean(df.to_dict(orient="records"))


def orthogroups(text: str) -> dict:
    """Parse an OrthoFinder Orthogroups.tsv (OrthoFinderInterface.parse_orthogroups) into per-group copy numbers."""
    lines = [ln for ln in text.splitlines() if ln.strip()]
    if len(lines) < 2:
        raise ValueError("expected a header line and at least one orthogroup")
    fd, path = tempfile.mkstemp(suffix=".tsv")
    try:
        with os.fdopen(fd, "w") as f:
            f.write("\n".join(lines) + "\n")
        groups = OrthoFinderInterface.parse_orthogroups(path)
    finally:
        os.unlink(path)
    db = OrthologyDatabase()
    for og in groups:
        db.add_orthogroup(og)
    species = sorted(db.species_ids)
    return clean({
        "species": species,
        "groups": [{"id": og.group_id, "counts": {sp: og.get_copy_number(sp) for sp in og.genes},
                    "n_genes": og.n_genes, "n_species": og.n_species, "single_copy": og.is_single_copy()}
                   for og in groups],
        "stats": db.get_statistics(),
    })
