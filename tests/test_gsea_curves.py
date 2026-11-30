"""Tests for GSEA running enrichment curves, gsea_prerank curve outputs, and plots.gsea_running_curves."""
from __future__ import annotations

import json
import sys
import types

import numpy as np
import pandas as pd
import pytest

from bioflow import enrich, methods, plots
from bioflow.project import init_project


def _naive_ks(stats: pd.Series, genes, weight: float = 1.0):
    s = stats.dropna().sort_values(ascending=False, kind="mergesort")
    in_set = set(genes)
    hits = np.array([g in in_set for g in s.index], dtype=bool)
    n_hit = int(hits.sum())
    n_miss = len(s) - n_hit
    w = np.abs(s.values[hits]) ** weight
    nr = float(w.sum())
    steps = np.where(hits, (np.abs(s.values) ** weight) / nr, -1.0 / n_miss)
    run = np.concatenate(([0.0], np.cumsum(steps)))
    i_max = int(np.argmax(np.abs(run)))
    return float(run[i_max]), run


@pytest.mark.parametrize("positive", [True, False])
def test_running_enrichment_matches_naive_ks(positive):
    rng = np.random.default_rng(7)
    genes = [f"G{i}" for i in range(60)]
    vals = np.linspace(5.0, -5.0, len(genes)) + rng.normal(0, 0.05, len(genes))
    stats = pd.Series(vals, index=genes)
    gset = [f"G{i}" for i in (range(2, 14, 2) if positive else range(44, 58, 2))]

    res = enrich.running_enrichment(stats, gset, weight=1.0)
    naive_es, full_run = _naive_ks(stats, gset, weight=1.0)

    assert abs(res["es"] - naive_es) < 1e-12
    assert res["n_genes"] == len(gset)
    assert res["n_total"] == len(genes)
    assert len(res["leading_edge"]) > 0
    curve = res["curve"]
    assert curve["rank"].iloc[0] == 0 and curve["es"].iloc[0] == 0.0
    assert curve["rank"].iloc[-1] == len(genes) and curve["es"].iloc[-1] == 0.0
    for _, row in curve.iterrows():
        assert abs(row["es"] - full_run[int(row["rank"])]) < 1e-12


def test_rank_profile_monotonic_bins():
    genes = [f"G{i}" for i in range(500)]
    stats = pd.Series(np.linspace(6.0, -6.0, len(genes)), index=genes)
    rp = enrich.rank_profile(stats, n_bins=50)
    assert len(rp) == 50
    assert list(rp.columns) == ["rank", "stat", "n_genes"]
    assert (np.diff(rp["rank"]) > 0).all()
    assert (np.diff(rp["stat"]) < 0).all()
    assert (rp["n_genes"] == 500).all()


def _install_mock_decoupler(monkeypatch, score_map):
    def fake_gsea(mat, net, tmin=10, times=1000, seed=0):
        sets = list(dict.fromkeys(net["source"]))
        row_name = mat.index[0]
        vals = {s: float(score_map.get(s, (1.2, 0.01))[0]) for s in sets}
        pvals = {s: float(score_map.get(s, (1.2, 0.01))[1]) for s in sets}
        return pd.DataFrame([vals], index=[row_name]), pd.DataFrame([pvals], index=[row_name])

    mt_mod = types.SimpleNamespace(gsea=fake_gsea)
    dc_mod = types.SimpleNamespace(mt=mt_mod)
    monkeypatch.setitem(sys.modules, "decoupler", dc_mod)


class _DummyAnnData:
    def __init__(self, uns):
        self.uns = uns


def _make_de_dict():
    genes = [f"Gene{i}" for i in range(1200)]
    de1 = pd.DataFrame({"gene": genes, "stat": np.linspace(5.0, -4.5, len(genes))})
    de2 = pd.DataFrame({"gene": genes, "stat": np.linspace(-4.8, 4.2, len(genes))})
    de3 = pd.DataFrame({"gene": genes, "stat": np.linspace(2.5, -2.5, len(genes))})
    return {"Model7d vs NC": de1, "Drug7d vs Model7d": de2, "Drug7d vs NC": de3}


def test_gsea_prerank_card_emits_curve_plot_data_and_renders_figures(tmp_path, monkeypatch):
    proj = init_project("gsea_curves", tmp_path)
    _install_mock_decoupler(monkeypatch, {
        "PMN (Nature 2019)": (-2.45, 1e-6),
        "SenMayo (PMID:35974106)": (2.10, 2e-5),
        "Reactome SASP (R-MMU-2559582)": (-1.95, 0.004),
        "WikiPathways SASP (WP3391)": (1.42, 0.08),
    })

    de_dict = _make_de_dict()
    pmn_sets = {"PMN (Nature 2019)": [f"Gene{i}" for i in range(10, 310, 6)]}
    sasp_sets = {
        "SenMayo (PMID:35974106)": [f"Gene{i}" for i in range(5, 250, 5)],
        "Reactome SASP (R-MMU-2559582)": [f"Gene{i}" for i in range(950, 1180, 6)],
        "WikiPathways SASP (WP3391)": [f"Gene{i}" for i in range(400, 750, 8)],
    }

    ad = _DummyAnnData({"bulk_de_7d": de_dict})
    methods.run("gsea_prerank", ad, proj, dataset="DS7d", de_key="bulk_de_7d", gene_sets=pmn_sets,
                prefix="gsea_pmn", tmin=5, times=200, seed=1)
    methods.run("gsea_prerank", ad, proj, dataset="DS7d", de_key="bulk_de_7d", gene_sets=sasp_sets,
                prefix="gsea_sasp", tmin=5, times=200, seed=1)

    t_pmn = pd.read_csv(proj / "results/tables/DS7d/gsea_pmn_Model7d_vs_NC.csv")
    assert {"set", "score", "pvalue", "padj", "n_genes", "es", "n_leading_edge", "leading_edge"} <= set(t_pmn.columns)
    for kind in ("stats", "curves", "ticks", "ranks"):
        assert (proj / f"results/figures/plot_data/DS7d/gsea_pmn_{kind}.csv").exists()
        assert (proj / f"results/figures/plot_data/DS7d/gsea_sasp_{kind}.csv").exists()

    out1 = plots.gsea_running_curves(
        proj, prefix="DS7d/gsea_pmn",
        comparisons=["Model7d vs NC", "Drug7d vs Model7d", "Drug7d vs NC"],
        pathways=list(pmn_sets), palette_key="pmn_test",
        name="7d__Figure16_PMN_test",
    )
    out2 = plots.gsea_running_curves(
        proj, prefix="DS7d/gsea_sasp",
        comparisons=["Model7d vs NC", "Drug7d vs Model7d", "Drug7d vs NC"],
        pathways=list(sasp_sets), palette_key="sasp_test",
        name="7d__Figure17_SASP_test",
    )

    from PIL import Image

    for paths, max_h in ((out1, 820), (out2, 940)):
        assert len(paths) == 2
        for p in paths:
            assert p.exists()
        png_path = next(p for p in paths if p.suffix == ".png")
        with Image.open(png_path) as im:
            assert im.height < max_h
        chk = json.loads(paths[0].with_suffix(".check.json").read_text(encoding="utf-8"))
        assert chk["ok"] is True, chk["issues"]
        assert chk["issues"] == []

    import matplotlib as mpl
    cm = mpl.colormaps["bioflow_diverging"]
    assert cm(1.0)[0] > cm(1.0)[2]  # positive stat (+vmax, left end) is warm red
    assert cm(0.0)[2] > cm(0.0)[0]  # negative stat (-vmin, right end) is cool blue
