from __future__ import annotations

import json
from unittest.mock import patch

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from bioflow import decisions, figures, gate, plots, recipes
from bioflow.project import init_project


def _data(kind: str) -> pd.DataFrame:
    if kind == "dotplot_split":
        return pd.DataFrame({
            "gene": ["Cd3d", "Ms4a1", "Cd3d", "Ms4a1", "Cd3d", "Ms4a1"],
            "cell_type": ["T", "T", "T", "T", "B", "B"],
            "condition": ["Ctrl", "Ctrl", "Tx", "Tx", "Ctrl", "Ctrl"],
            "frac_expr": [0.85, 0.0, 0.92, 0.0, np.nan, 0.78],
            "mean_expr": [2.4, 0.0, 3.1, 0.0, np.nan, 2.9],
        })
    if kind == "heatmap_square":
        df = pd.DataFrame(
            [[1.2, np.nan, -0.4], [-1.1, 0.0, 0.8]],
            index=pd.Index(["GeneA", "GeneB"], name="gene"),
            columns=["Ctrl", "Missing", "Tx"],
        )
        return df
    if kind == "qc_violin":
        return pd.DataFrame({
            "sample": ["S1", "S2"] * 4,
            "total_counts": [12000, 18500, 9400, 15200, 11000, 16400, 10200, 14900],
            "n_genes_by_counts": [2100, 3100, 1800, 2900, 2050, 3050, 1950, 2750],
            "pct_counts_mt": [2.1, 6.4, 3.2, 5.1, 4.5, 2.8, 1.9, 7.2],
        })
    if kind == "forest":
        return pd.DataFrame({
            "label": ["Cohort 1", "Cohort 2", "Meta"],
            "log2FoldChange": [1.2, -0.9, 0.8],
            "ci_low": [0.4, -1.6, 0.2],
            "ci_high": [2.0, -0.2, 1.4],
            "padj": [0.004, 0.018, 0.011],
        })
    if kind == "ccc_bubble":
        return pd.DataFrame({
            "source": ["Kupffer", "Neutrophil", "Kupffer"],
            "target": ["Hepatocyte", "Kupffer", "Endothelial"],
            "ligand_complex": ["Tnf", "Thbs1", "Ccl2"],
            "receptor_complex": ["Tnfrsf1a", "Cd47", "Ccr2"],
            "padj": [0.0, 0.003, 0.04],
            "magnitude_rank": [0.02, 0.15, 0.45],
        })
    if kind == "trajectory":
        return pd.DataFrame({
            "UMAP1": np.linspace(0, 3, 12),
            "UMAP2": np.sin(np.linspace(0, 3, 12)),
            "dpt_pseudotime": np.linspace(0, 1, 12),
            "Hmox1": np.linspace(0.2, 2.8, 12),
            "Cyp7a1": np.linspace(2.4, 0.3, 12),
        })
    if kind == "branched_fate_heatmap":
        xs = np.linspace(-1.0, 1.0, 40)
        pre = np.exp(-(xs**2) / 0.12) * 3.2 - 1.0
        left = np.exp(-((xs + 0.85) ** 2) / 0.14) * 3.2 - 1.0
        right = np.exp(-((xs - 0.85) ** 2) / 0.14) * 3.2 - 1.0
        genes = [
            "Cd177", "Mmp9", "Mmp8", "Ngp", "Camp", "Ltf",
            "Cxcl2", "Ccl3", "Ninj1", "Hilpda", "Il1rn", "Nfkbia",
            "Isg15", "Rsad2", "Ifit1", "Cxcl10", "Stat1", "Oasl1",
        ]
        rows = np.vstack([
            *(pre + 0.05 * i for i in range(6)),
            *(left + 0.05 * i for i in range(6)),
            *(right + 0.05 * i for i in range(6)),
        ])
        df = pd.DataFrame(rows, index=pd.Index(genes, name="gene"), columns=[f"pt_{i:02d}" for i in range(40)])
        df.insert(0, "cluster", ["Pre-branch"] * 6 + ["IS-II fate"] * 6 + ["IFN fate"] * 6)
        return df
    if kind == "upset":
        return pd.DataFrame({
            "gene": ["G1", "G2", "G2", "G3", "G4", "G4", "G4"],
            "dataset": ["scRNA", "scRNA", "Spatial", "Spatial", "scRNA", "Spatial", "Bulk"],
        })
    if kind == "quadrant":
        return pd.DataFrame({
            "gene": list("ABCDEF"),
            "lfc_x": [1.4, -2.1, 1.1, -1.0, 2.2, -1.3],
            "lfc_y": [2.0, -1.4, -1.2, 1.1, 1.6, -2.1],
        })
    if kind == "ma_plot":
        return pd.DataFrame({
            "baseMean": [12, 45, 220, 800],
            "log2FoldChange": [0.4, -2.1, 1.8, -0.2],
            "padj": [0.3, 0.004, 0.012, 0.6],
        })
    return pd.DataFrame({
        "condition": ["Ctrl", "Tx"] * 5,
        "event": [1, 1, 0, 1, 1, 0, 0, 1, 1, 0],
        "time": [1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 4.2, 5.5, 6.0, 6.5],
    })


@pytest.mark.parametrize("style", ["default", "arial8_minimal"])
@pytest.mark.parametrize(
    "kind",
    [
        "dotplot_split",
        "heatmap_square",
        "qc_violin",
        "forest",
        "ccc_bubble",
        "trajectory",
        "branched_fate_heatmap",
        "upset",
        "quadrant",
        "ma_plot",
        "kaplan_meier",
    ],
)
def test_extended_plots_pass_strict_8pt_arial_checks(tmp_path, style, kind):
    proj = init_project(f"plot_{kind}_{style}", tmp_path)
    figures.save_plot_data(_data(kind), proj, kind)
    kwargs = {"genes": ("Hmox1", "Cyp7a1")} if kind == "trajectory" else {}
    if kind == "branched_fate_heatmap":
        kwargs = {
            "left_label": "IS-II fate",
            "pre_label": "Pre-branch",
            "right_label": "IFN fate",
            "mark_genes": ("Cd177", "Mmp9", "Cxcl2", "Isg15"),
        }
    if kind == "qc_violin":
        kwargs["metrics"] = ("total_counts", "n_genes", "pct_mt")
        kwargs["thresholds"] = {"pct_mt": 5.0}
    with figures.use_style(style):
        paths = getattr(plots, kind)(proj, kind, **kwargs)
    assert {p.suffix for p in paths} == {".pdf", ".png"}
    assert all(p.stat().st_size > 0 for p in paths)
    chk = json.loads(paths[0].with_suffix(".check.json").read_text(encoding="utf-8"))
    assert chk["ok"] is True, chk["issues"]
    assert chk["issues"] == []


def test_split_panel_primitives_compose_inside_layout(tmp_path):
    proj = init_project("composed", tmp_path)
    figures.save_plot_data(_data("qc_violin"), proj, "qc")
    figures.save_plot_data(_data("trajectory"), proj, "traj")
    figures.save_plot_data(_data("upset"), proj, "upset")
    figures.save_plot_data(_data("heatmap_square"), proj, "hm")
    fig, ax = figures.layout("AA;BC;DD", width="double", height_mm=195, height_ratios=[1.0, 1.0, 1.1])
    plots.qc_violin(proj, "qc", ax=ax["A"])
    plots.trajectory(proj, "traj", genes=("Hmox1",), ax=ax["B"])
    plots.heatmap_square(proj, "hm", ax=ax["C"])
    plots.upset(proj, "upset", ax=ax["D"])
    out = figures.save_figure(fig, proj / "results" / "figures" / "Figure_composed")
    plt.close(fig)
    chk = json.loads(out[0].with_suffix(".check.json").read_text(encoding="utf-8"))
    assert chk["ok"] is True, chk["issues"]
    assert chk["issues"] == []


def test_bold_text_and_non_uniform_size_rejected_by_check():
    figures.apply_style()
    fig, ax = plt.subplots(figsize=figures.fig_size("single", 50))
    ax.plot([0, 1], [0, 1], color=figures.palette()[0])
    ax.set_title("Bold title", fontweight="bold")
    ax.text(0.5, 0.5, "Big label", fontsize=11)
    issues = " | ".join(figures.check_figure(fig))
    plt.close(fig)
    assert "non-regular weight" in issues
    assert "non-uniform font size" in issues


def test_redraw_from_saved_data_respects_gate_and_preserves_caption(tmp_path):
    proj = init_project("redraw_proj", tmp_path)
    (proj / "plan.yaml").write_text("datasets:\n- id: sc\n  recipe: sc_condition\n", encoding="utf-8")
    summary = proj / "results" / "summary" / "sc.json"
    summary.parent.mkdir(parents=True, exist_ok=True)
    summary.write_text("{}", encoding="utf-8")
    figures.save_plot_data(
        pd.DataFrame({"UMAP1": [0.0, 1.0], "UMAP2": [0.0, 1.0], "cell_type": ["A", "B"]}),
        proj,
        "sc/umap",
    )
    cap_file = proj / "results" / "figures" / "Figure_sc.caption.md"
    cap_file.write_text("Original user-edited caption.\n", encoding="utf-8")

    def saved_embedding(project, d, s):
        return plots.embedding(project, "sc/umap", name="Figure_sc")[0].with_suffix("")

    with patch.object(recipes, "sc_figure", saved_embedding):
        rep1 = figures.redraw_project(proj, dataset="sc")
        assert rep1["sc"]["ok"] is True
        assert cap_file.read_text(encoding="utf-8") == "Original user-edited caption.\n"
        assert not (proj / "results" / "figures" / "redraw.json").exists()

        png = proj / "results" / "figures" / "Figure_sc.png"
        before = png.read_bytes()
        pal_path = proj / "palette_lock.json"
        pal = json.loads(pal_path.read_text(encoding="utf-8"))
        pal["cell_type"]["A"] = figures.lock()["palettes"]["categorical"][3]
        pal_path.write_text(json.dumps(pal), encoding="utf-8")
        rep2 = figures.redraw_project(proj)
        assert rep2["sc"]["ok"] is True
        assert png.read_bytes() != before

        # Open gate ask decision blocks redraw even if summary JSON did not carry status="block"
        with pytest.raises(decisions.DecisionPending):
            decisions.ask(
                proj,
                "sc:gate:unit_of_replication",
                "Cell-level p-values",
                [{"id": "fix", "label": "Fix"}, {"id": "drop", "label": "Drop"}],
                "fix",
                dataset="sc",
                step="09_figures",
            )
        assert decisions.pending(proj)
        rep_blocked = figures.redraw_project(proj)
        assert rep_blocked["sc"]["ok"] is False
        assert "blocked" in rep_blocked["sc"]["skipped"]

        # Gate file block also blocks redraw after resolving the decision
        decisions.resolve(proj, "sc:gate:unit_of_replication", "fix")
        gate.write(
            proj,
            "sc",
            [{"id": "unit_of_replication", "level": "block", "hard": True, "en": "cell-level p-values"}],
            {},
        )
        assert gate.open_blocks(proj)
        assert figures.redraw_project(proj)["sc"]["ok"] is False

    with pytest.raises(ValueError):
        figures.redraw_project(proj, style="../bad")


@pytest.mark.parametrize("style", ["default", "arial8_minimal"])
def test_diverging_cmap_uses_restrained_mineral_palette(style):
    import matplotlib as mpl
    import matplotlib.colors as mcolors

    with figures.use_style(style):
        lock = figures.lock()
        assert "diverging_cmap" not in lock
        cm = mpl.colormaps[figures.cmap("diverging")]
        expected = lock["palettes"]["diverging"]
        assert mcolors.to_hex(cm(0.0)).upper() == expected[0].upper()
        assert np.allclose(cm(0.5)[:3], mcolors.to_rgb(expected[2]), atol=0.01)
        assert mcolors.to_hex(cm(1.0)).upper() == expected[-1].upper()
