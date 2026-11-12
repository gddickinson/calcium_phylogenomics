"""Write tests/fixtures/engine_fixture.json: inputs and the Python results (web/analysis.py, i.e. the toolkit's own
analysis code) that the JS port (web/static/cp_engine.js) must reproduce. Synthetic cases are generated here with a
fixed seed to exercise edge cases (ties, large samples, missing values, constant traits); they are test inputs only.

Run: python scripts/make_engine_fixture.py
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from web import analysis  # noqa: E402
from web.reference import demo, reference  # noqa: E402

OUT = ROOT / "tests" / "fixtures" / "engine_fixture.json"


def synthetic(seed: int, n: int, ties: bool) -> dict:
    rs = np.random.RandomState(seed)
    clades = ["Chlorophyta", "Bryophytes", "Monocots", "Eudicots", "Gymnosperms", "Unlisted_clade"]
    species = [f"SP{i:03d}" for i in range(n)]
    ds = {"name": f"synthetic {seed}", "source": "user", "species": species, "clade": {}, "families": {},
          "numeric": {"branch_length": {}, "divergence_time": {}, "trait_a": {}, "trait_const": {}}}
    for i, sp in enumerate(species):
        if i % 11 != 5:
            ds["clade"][sp] = clades[rs.randint(len(clades))]
    for fam, scale in (("FAM1", 6), ("FAM2", 30), ("FAM3", 2)):
        col = {}
        for i, sp in enumerate(species):
            if i % 7 == 3 and fam != "FAM1":
                continue                                   # missing value
            col[sp] = int(rs.randint(0, scale)) if ties else int(i * 3 + rs.randint(0, 3) * 1000 + 1)
        ds["families"][fam] = col
    for sp in species:
        ds["numeric"]["branch_length"][sp] = float(np.round(rs.uniform(0.05, 1.2), 4))
        if rs.rand() > 0.2:
            ds["numeric"]["divergence_time"][sp] = float(rs.choice([0.0, 50.0, 140.0, 450.0, 1000.0]))
        ds["numeric"]["trait_a"][sp] = float(np.round(rs.normal(5, 2), 3))
        ds["numeric"]["trait_const"][sp] = 4.0
    return ds


def main():
    ref = reference()
    d = demo()
    demo_ds = d["dataset"]
    syn_ties = synthetic(7, 40, ties=True)
    syn_large = synthetic(11, 60, ties=False)
    syn_small = synthetic(3, 14, ties=False)
    two = {"name": "two", "source": "user", "species": ["A", "B"], "clade": {"A": "Monocots", "B": "Eudicots"},
           "families": {"F": {"A": 1, "B": 4}}, "numeric": {"t": {"A": 2.0, "B": 3.5}}}
    runs = [
        ("demo CPK", demo_ds, d["params"]),
        ("demo CBL by clade", demo_ds, {"family": "CBL", "ancestral_count": 1, "fold_change_threshold": 2.0,
                                        "grouping": "clade", "time_column": None, "trait": "trait_genome_size_mb"}),
        ("demo CPK land plants", demo_ds, {"family": "CPK", "ancestral_count": 1, "fold_change_threshold": 3.0,
                                           "grouping": "land_plant", "time_column": "branch_length",
                                           "trait": "trait_n_genes"}),
    ]
    for name, ds in (("ties", syn_ties), ("large", syn_large), ("small", syn_small)):
        for fam in ds["families"]:
            for grouping, tcol, trait in (("clade", "divergence_time", "trait_a"),
                                          ("land_plant", "branch_length", "trait_const"),
                                          ("angiosperm", None, "trait_a")):
                runs.append((f"{name} {fam} {grouping}", ds, {"family": fam, "ancestral_count": 3,
                                                               "fold_change_threshold": 1.5, "grouping": grouping,
                                                               "time_column": tcol, "trait": trait}))
    runs.append(("two points", two, {"family": "F", "ancestral_count": 1, "fold_change_threshold": 2.0,
                                     "grouping": "clade", "time_column": None, "trait": "t"}))
    cases = [{"name": n, "dataset": ds, "params": p, "expected": analysis.analyze(ds, p)} for n, ds, p in runs]

    e = d["enrichment"]
    enr_inputs = [
        ("example", e["expanded"], e["all_families"], e["categories"]),
        ("outside universe", ["CPK", "CBL"], ["CPK", "CBL", "GLR", "ACA"], {"Sensor": ["CPK", "CBL", "CML"],
                                                                            "Channel": ["GLR", "CNGC"]}),
        ("reference categories", ["CPK", "CML", "CIPK", "GLR", "ACA"], [f["id"] for f in ref["families"]],
         ref["categories"]),
        ("nothing expanded", [], ["A", "B", "C"], {"X": ["A"], "Y": ["B", "C"]}),
    ]
    enrich = [{"name": n, "expanded": x, "all_families": a, "categories": c,
               "expected": analysis.enrichment(x, a, c)} for n, x, a, c in enr_inputs]

    tsv = ("Orthogroup\tARATH\tORYSA\tCHLRE\r\nOG0000000\tAT1, AT2, AT3\tOs1\t\r\n"
           "OG0000001\tAT4\tOs2\tCr1\r\n\r\nOG0000002\t\tOs3, Os4\t\nOG0000003\tAT5\t\t\n")
    ortho = [{"name": "small tsv", "text": tsv, "expected": analysis.orthogroups(tsv)}]

    fx = {"reference": {k: ref[k] for k in ("land_plant_clades", "angiosperm_clades")},
          "demo": {"csv": d["csv"], "dataset": demo_ds}, "cases": cases, "enrichment": enrich,
          "orthogroups": ortho}
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(fx, separators=(",", ":")) + "\n")
    print(f"wrote {OUT.relative_to(ROOT)}: {len(cases)} analysis cases, {len(enrich)} enrichment, {len(ortho)} TSV")


if __name__ == "__main__":
    main()
