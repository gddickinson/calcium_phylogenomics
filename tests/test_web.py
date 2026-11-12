"""Web interface tests: every exported endpoint answers, the static build is complete, and the JS engine tests pass.

Run: python -m pytest -q tests/test_web.py
"""
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from web.app import STATIC, STATIC_ENDPOINTS, app  # noqa: E402

client = TestClient(app)


def test_index_served():
    r = client.get("/")
    assert r.status_code == 200 and "static/main.js" in r.text


@pytest.mark.parametrize("path", STATIC_ENDPOINTS)
def test_endpoint(path):
    r = client.get("/api" + path)
    assert r.status_code == 200, r.text
    assert r.json() is not None


def test_static_build(tmp_path):
    sys.path.insert(0, str(ROOT / "scripts"))
    import build_static
    build_static.build(tmp_path / "site")
    assert (tmp_path / "site" / "index.html").read_text().count("APP_STATIC") == 1
    for path in STATIC_ENDPOINTS:
        assert (tmp_path / "site" / "api" / (path.strip("/") + ".json")).exists()


def test_static_assets_referenced_exist():
    html = (STATIC / "index.html").read_text()
    for name in ("style.css", "main.js"):
        assert f"static/{name}" in html and (STATIC / name).exists()


@pytest.mark.skipif(not shutil.which("node"), reason="node not installed")
def test_js_engine():
    tests = sorted(STATIC.glob("*.test.mjs"))
    for t in tests:
        r = subprocess.run(["node", str(t)], capture_output=True, text=True)
        assert r.returncode == 0, r.stdout + r.stderr


# --- project-specific -------------------------------------------------------------------------------------------
import json  # noqa: E402
import os  # noqa: E402

FIXTURE = ROOT / "tests" / "fixtures" / "engine_fixture.json"


def test_demo_is_labelled_illustrative():
    d = client.get("/api/demo").json()
    assert d["dataset"]["source"] == "demo" and "Illustrative, not results" in d["note"]
    assert d["dataset"]["families"]["CPK"]["ARATH"] == 34


def test_analyze_demo_matches_toolkit():
    d = client.get("/api/demo").json()
    r = client.post("/api/analyze", json={"dataset": d["dataset"], "params": d["params"]}).json()
    assert r["profile"]["max_species"] == "ARATH" and len(r["expansions"]) == 6
    angio = next(t for t in r["clade_tests"] if t["clade"] == "Angiosperms")
    assert abs(angio["p_value"] - 1 / 35) < 1e-12        # exact Mann-Whitney: 1 of C(7,3) arrangements
    assert r["rates"]["birth_death"]["total_change"] == 139


def test_bad_requests_are_400():
    d = client.get("/api/demo").json()
    bad = client.post("/api/analyze", json={"dataset": d["dataset"], "params": {"family": "NOPE"}})
    assert bad.status_code == 400 and "NOPE" in bad.text
    assert client.post("/api/orthogroups", json={"text": "Orthogroup\tA\n"}).status_code == 400
    assert client.post("/api/enrichment", json={"expanded": [], "all_families": ["A"], "categories": {}}).status_code == 400


def _close(got, exp, path=""):
    if isinstance(exp, float) or isinstance(got, float):
        assert got == pytest.approx(exp, rel=1e-6, abs=1e-9), path
    elif isinstance(exp, dict):
        assert set(got) == set(exp), path
        for k in exp:
            _close(got[k], exp[k], f"{path}.{k}")
    elif isinstance(exp, list):
        assert len(got) == len(exp), path
        for i, (g, e) in enumerate(zip(got, exp)):
            _close(g, e, f"{path}[{i}]")
    else:
        assert got == exp, path


@pytest.mark.skipif(bool(os.environ.get("CI")), reason="discrete choices (p < 0.05) from float maths may differ on Linux")
def test_engine_fixture_is_current():
    """tests/fixtures/engine_fixture.json still matches the Python analyses (regenerate: scripts/make_engine_fixture.py)."""
    from web import analysis
    fx = json.loads(FIXTURE.read_text())
    for c in fx["cases"]:
        _close(analysis.analyze(c["dataset"], c["params"]), c["expected"], c["name"])
    for c in fx["enrichment"]:
        _close(analysis.enrichment(c["expanded"], c["all_families"], c["categories"]), c["expected"], c["name"])
    for c in fx["orthogroups"]:
        _close(analysis.orthogroups(c["text"]), c["expected"], c["name"])
    assert fx["demo"]["csv"] == client.get("/api/demo").json()["csv"]
