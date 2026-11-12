"""Packaging metadata: pyproject.toml must name a build backend that exists, or `pip install .` fails."""
import importlib
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def test_build_backend_importable():
    cfg = tomllib.loads((ROOT / "pyproject.toml").read_text())
    backend = cfg["build-system"]["build-backend"]
    module, _, obj = backend.partition(":")
    mod = importlib.import_module(module)
    if obj:
        for part in obj.split("."):
            mod = getattr(mod, part)
    assert hasattr(mod, "build_wheel")


def test_wheel_installs_the_flat_modules_only():
    cfg = tomllib.loads((ROOT / "pyproject.toml").read_text())
    mods = cfg["tool"]["setuptools"]["py-modules"]
    assert sorted(mods) == sorted(p.stem for p in (ROOT / "src").glob("*.py") if p.stem != "__init__")
