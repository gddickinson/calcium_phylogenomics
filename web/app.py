"""FastAPI web app for Calcium Phylogenomics: serves the front end in static/ and the JSON API under /api.

Run with `python run_web.py` (http://127.0.0.1:8207, local only). `scripts/build_static.py` exports every path in
STATIC_ENDPOINTS to JSON for the GitHub Pages site, so keep that list in step with the GET routes below. The POST
routes run the toolkit's Python analyses (web/analysis.py); on the static site static_api.js answers them with the JS
port (cp_engine.js), which tests/fixtures/engine_fixture.json checks against Python.
"""
from pathlib import Path

from fastapi import Body, FastAPI, HTTPException
from fastapi.responses import FileResponse
from fastapi.staticfiles import StaticFiles

from web import analysis
from web.reference import demo, reference
from genome_data import Ca2SignalingGenes, TaxonomyHelper  # noqa: E402  (src/ is on sys.path via web.reference)

STATIC = Path(__file__).resolve().parent / "static"
MAX_TEXT = 20 * 1024 * 1024

app = FastAPI(title="Calcium Phylogenomics")
app.mount("/static", StaticFiles(directory=STATIC), name="static")


@app.get("/", include_in_schema=False)
def index():
    return FileResponse(STATIC / "index.html")


@app.get("/api/info")
def info():
    """Project summary for the home page (counts come from the toolkit's code)."""
    d = demo()["dataset"]
    return {
        "title": "Calcium Phylogenomics",
        "repo": "calcium_phylogenomics",
        "description": "A toolkit for phylogenomic analysis of Ca2+ signalling gene families across plant genomes: "
                       "copy-number profiles, expansion/contraction, clade tests, birth-death rates, trait "
                       "correlation and functional enrichment.",
        "n_families": len(Ca2SignalingGenes.get_all_families()),
        "n_clades": len(TaxonomyHelper.CLADES),
        "n_demo_species": len(d["species"]),
        "n_demo_families": len(d["families"]),
    }


@app.get("/api/reference")
def get_reference():
    return reference()


@app.get("/api/demo")
def get_demo():
    return demo()


def _run(fn, *args):
    try:
        return fn(*args)
    except (ValueError, KeyError, TypeError) as e:
        raise HTTPException(400, str(e))


@app.post("/api/analyze")
def analyze(payload: dict = Body(...)):
    """Per-family analyses: {dataset, params} -> profile, expansions, clade tests, rates, trait correlation."""
    return _run(analysis.analyze, payload.get("dataset") or {}, payload.get("params") or {})


@app.post("/api/enrichment")
def enrichment(payload: dict = Body(...)):
    """Fisher's exact test per functional category: {expanded, all_families, categories}."""
    return _run(analysis.enrichment, payload.get("expanded") or [], payload.get("all_families") or [],
                payload.get("categories") or {})


@app.post("/api/orthogroups")
def orthogroups(payload: dict = Body(...)):
    """Parse OrthoFinder Orthogroups.tsv text: {text} -> per-orthogroup copy numbers and statistics."""
    text = payload.get("text") or ""
    if len(text) > MAX_TEXT:
        raise HTTPException(413, "File too large for the web app (20 MB).")
    return _run(analysis.orthogroups, text)


# GET paths (without the /api prefix) written to the static site as api/<path>.json.
STATIC_ENDPOINTS = ["/info", "/reference", "/demo"]
