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


def test_projects_must_live_outside_repo():
    from bioflow.project import ROOT
    with pytest.raises(ValueError):
        init_project("x", ROOT / "projects")


def test_palette_lock_stable(tmp_path):
    a = figures.palette_lock(tmp_path, "cell_type", ["B", "A"])
    b = figures.palette_lock(tmp_path, "cell_type", ["A", "C", "B"])
    assert a["A"] == b["A"] and a["B"] == b["B"] and b["C"] not in (a["A"], a["B"])
    c = figures.palette_lock(tmp_path, "condition", ["Sham", "IR"])
    assert c["IR"] == figures.lock()["palettes"]["condition"]["IR"]


def test_rasterize_dense_scatter(styled, tmp_path):
    fig, ax = plt.subplots()
    coll = ax.scatter(range(20000), range(20000), s=1, color=figures.palette()[0])
    figures.save_figure(fig, tmp_path / "dense", check=False)
    assert coll.get_rasterized()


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
    chk = json.loads((root / "results" / "figures" / "ok.check.json").read_text(encoding="utf-8"))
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
                   "Rounded 3.20 x 10^-6 is fine and so is 0.4%.\n"
                   "## References\n1. Something 99.9\n", encoding="utf-8")
    bad = report.check_numbers(root)
    assert len(bad) == 1 and "7.77" in bad[0]


def _de_project(tmp_path):
    root = init_project("dir", tmp_path)
    pd.DataFrame({"gene": ["Cxcl2", "Cyp7a1"], "log2FoldChange": [2.4, -2.0],
                  "padj": [1e-10, 1e-8]}).to_csv(root / "results/tables/de_Kupffer.csv", index=False)
    pd.DataFrame({"sample": list("abcdef"), "n_cells_after": [300] * 6}).to_csv(
        root / "results/tables/qc_summary.csv", index=False)
    return root


def test_direction_check(tmp_path):
    root = _de_project(tmp_path)
    rep = report.new_report(root, "t")
    rep.write_text("## Results\nIn Kupffer cells Cxcl2 was upregulated after IR.\n"
                   "Cyp7a1 was increased in IR.\nCxcl2 被下调。\n", encoding="utf-8")
    bad = report.check_directions(root)
    assert len(bad) == 2
    assert "Cyp7a1" in bad[0] and "Cxcl2" in bad[1]


def test_unit_check(tmp_path):
    root = _de_project(tmp_path)
    rep = report.new_report(root, "t")
    rep.write_text("## Results\nIR vs Sham was significant (p < 0.001, n = 1,520 cells).\n"
                   "Pseudobulk DE was significant (padj < 0.05, n = 3 mice per group).\n"
                   "Kupffer fraction rose (P = 0.01, n = 1200).\n", encoding="utf-8")
    bad = report.check_units(root)
    assert len(bad) == 2 and bad[0].startswith("line 2") and bad[1].startswith("line 4")


def test_manifest(tmp_path):
    root = init_project("x", tmp_path)
    assert json.loads(write_manifest(root, seed=0).read_text(encoding="utf-8"))["seed"] == 0


def test_layout_checks_width_and_letters(styled):
    from bioflow.figures import layout, check_figure
    fig, ax = layout("AB", width="single", height_mm=50, letters=False)
    fig._bioflow_panels = ["A", "B"]
    issues = " | ".join(check_figure(fig))
    assert "panel letters" in issues
    fig.set_figwidth(150 / 25.4)
    assert "expected 89 mm" in " | ".join(check_figure(fig))


def test_gene_label_italic(tmp_path):
    assert figures.gene_label("Cxcl2") == "Cxcl2"
    italic_style = json.loads(figures.LOCK.read_text(encoding="utf-8"))
    italic_style["fonts"]["italic_genes"] = True
    custom = tmp_path / "italic_style.json"
    custom.write_text(json.dumps(italic_style), encoding="utf-8")
    with figures.use_style(custom):
        assert figures.gene_label("Cxcl2") == r"$\mathit{Cxcl2}$"


def test_style_presets_switch_locked_colours(tmp_path):
    base = figures.palette_lock(tmp_path, "condition", ["Control", "Dex"])
    for name in ("ocean", "terracotta", "okabe_ito"):
        with figures.use_style(name):
            P = figures.lock()["palettes"]
            pal = figures.palette_lock(tmp_path, "condition", ["Control", "Dex"])
            assert pal["Control"] == P["condition"]["Control"]  # named slot moves with the preset
            assert pal["Dex"] in P["categorical"]
            assert pal != base
    assert figures.palette_lock(tmp_path, "condition", ["Control", "Dex"]) == base  # file stays in default terms
    figures.set_project_style(tmp_path, "ocean")
    assert figures.project_style(tmp_path) == "ocean"
    figures.set_project_style(tmp_path, "default")
    assert figures.project_style(tmp_path) is None
