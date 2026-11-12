"""Regression test: the GUI's "Analyze Family Evolution" showed the example CPK copy numbers under whichever
family was selected (e.g. GLR, CNGC), presenting CPK numbers as another family's. It must only analyse families the
example data actually has (src/example_data.py) and refuse the others.

Needs a display for Tk; skipped where none is available (CI).
"""
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
tk = pytest.importorskip("tkinter")


@pytest.fixture
def gui(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)          # the GUI creates ./results
    import gui_app
    for name in ("showinfo", "showwarning", "showerror"):
        monkeypatch.setattr(gui_app.messagebox, name, lambda *a, **k: None)
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display for Tk")
    root.withdraw()
    app = gui_app.CalciumPhylogenomicsGUI(root)
    app.load_example_database()
    yield app
    root.destroy()


def test_family_without_example_data_is_not_given_cpk_numbers(gui):
    gui.family_var.set("GLR")
    gui.analyze_family_evolution()
    assert "GLR" not in gui.gene_families


def test_cpk_example_still_analysed(gui):
    gui.family_var.set("CPK")
    gui.analyze_family_evolution()
    assert gui.gene_families["CPK"].copy_numbers["ARATH"] == 34
