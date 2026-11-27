import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import pytest

from bioflow import figures, methods, report, search
from bioflow.project import init_project, write_manifest


@pytest.fixture
def styled():
    try:
        figures.apply_style()
    except RuntimeError:
        pytest.skip("allowed font not installed")


def test_cards_valid():
    assert methods.load_cards()
    assert methods.check_all() == {}


def test_method_search_defaults_first():
    res = methods.search(modality="spatial", slot="07_spatial_deconvolution")
    assert res[0]["id"] == "cell2location_deconvolution"


def test_modality_guess():
    assert search.guess_modality("10x Visium of liver") == "spatial"
    assert search.guess_modality("single-nucleus RNA-seq") == "snRNA-seq"
    assert search.guess_modality("scRNA-seq of liver") == "scRNA-seq"


def test_palette_stable():
    p = figures.palette("condition", ["Sham", "IR", "Other"])
    assert p["IR"] == figures.lock()["palettes"]["condition"]["IR"]


def test_clean_figure_passes(styled, tmp_path):
    root = init_project("Hepatic IR injury", tmp_path)
    fig, ax = plt.subplots(figsize=figures.fig_size("single", 50))
    pal = figures.palette("condition", ["Sham", "IR"])
    ax.bar(["Sham", "IR"], [1, 2], color=[pal["Sham"], pal["IR"]])
    ax.set_ylabel("Score")
    out = figures.save_figure(fig, root / "results" / "figures" / "ok")
    assert all(p.exists() for p in out)
    chk = json.loads((root / "results" / "figures" / "ok.check.json").read_text())
    assert chk["ok"], chk["issues"]


def test_bad_figure_flagged(styled):
    fig, ax = plt.subplots(figsize=(2, 2))
    ax.bar(["a", "b"], [1, 2], color=["#ff0000", "#00ff00"])
    ax.text(0, 1, "overlapping label", fontsize=3)
    ax.text(0, 1, "overlapping label", fontsize=3)
    issues = " | ".join(figures.check_figure(fig))
    assert "font too small" in issues
    assert "text overlap" in issues
    assert "not in style.json" in issues


def test_report_number_check(tmp_path):
    root = init_project("Hepatic IR injury", tmp_path)
    pd.DataFrame({"gene": ["Cxcl2", "Hmox1"], "log2FC": [2.41, 1.07],
                  "padj": [3.2e-6, 0.004]}).to_csv(root / "results/tables/de.csv", index=False)
    rep = report.new_report(root, "Test")
    rep.write_text("## Results\nCxcl2 rose (log2FC 2.41, padj 3.2e-6); Hmox1 log2FC 1.1.\n"
                   "A made-up value 7.77 appears. Published in 2024 (PMID 12345678).\n"
                   "## References\n1. Something 99.9\n")
    bad = report.check_numbers(root)
    assert len(bad) == 1 and "7.77" in bad[0]


def test_manifest(tmp_path):
    root = init_project("x", tmp_path)
    assert json.loads(write_manifest(root, seed=0).read_text())["seed"] == 0
