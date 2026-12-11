"""Enrichment small cards added 2026-12-11 (GO / Reactome ORA, GSVA + limma): known answers on toy and package
example data. The vignette references (bit-for-bit) are in the cards' verify.yaml; these are the receipts."""
import numpy as np
import pytest

from bioflow import methods, rcall, toydata


def _need(*pk):
    if rcall.missing(list(pk)):
        pytest.skip(f"R packages {pk} not installed")


def _logcpm(a):
    a.X = np.log2(a.X / np.maximum(a.X.sum(axis=1, keepdims=True), 1.0) * 1e6 + 1).astype(float)
    return a


def test_gsva_limma_part_finds_planted_and_stays_calibrated():
    _need("GSVA", "limma")
    a = _logcpm(toydata.make_bulk(n_per_group=6, n_background=400, seed=31))
    rng = np.random.default_rng(31)
    bg = [g for g in a.var_names if g not in toydata.BULK_UP + toydata.BULK_DOWN]
    sets = {"UP_SET": toydata.BULK_UP, "DOWN_SET": toydata.BULK_DOWN,
            **{f"NULL_{i}": list(rng.choice(bg, 20, replace=False)) for i in range(20)}}
    out = methods.run("sample_gsva_ssgsea", a, None, gene_sets=sets, treated="IR", reference="Sham",
                      parts={"limma": True})
    info = out.uns["sample_gsva_ssgsea"]
    de = info["de"].set_index("pathway")
    assert info["test"] == "limma" and "limma" in info["parts"]
    assert de.loc["UP_SET", "padj"] < 0.01 and de.loc["UP_SET", "diff"] > 0
    assert de.loc["DOWN_SET", "padj"] < 0.01 and de.loc["DOWN_SET", "diff"] < 0
    assert (de.drop(["UP_SET", "DOWN_SET"])["padj"] < 0.05).sum() <= 1   # 20 null sets


def test_gsva_limma_is_the_default_comparison_and_can_be_switched_off():
    _need("GSVA", "limma")
    a = _logcpm(toydata.make_bulk(n_per_group=4, n_background=300, seed=32))
    out = methods.run("sample_gsva_ssgsea", a.copy(), None, gene_sets=toydata.BULK_SETS, treated="IR", reference="Sham")
    assert out.uns["sample_gsva_ssgsea"]["test"] == "limma" and not out.uns["sample_gsva_ssgsea"]["de"].empty
    off = methods.run("sample_gsva_ssgsea", a.copy(), None, gene_sets=toydata.BULK_SETS, treated="IR",
                      reference="Sham", parts={"limma": False})
    assert off.uns["sample_gsva_ssgsea"]["test"] is None and off.uns["sample_gsva_ssgsea"]["de"].empty
    assert off.uns["sample_gsva_ssgsea"]["parts"] == ["scores"]


def test_ora_go_and_reactome_parts_on_the_clusterprofiler_example():
    """DOSE::geneList (breast cancer, |log2FC| > 2): the clusterProfiler book's GO result is dominated by
    chromosome segregation / mitotic cell cycle, and ReactomePA's by the mitotic cell cycle."""
    _need("clusterProfiler", "DOSE", "org.Hs.eg.db", "ReactomePA")
    import pandas as pd
    import anndata as ad
    from bioflow import refdata
    res = refdata._rscript("ref_data_dose_genelist.R", {}, ("DOSE", "clusterProfiler", "org.Hs.eg.db"))
    de = res["tables"]["de"].assign(padj=0.0)
    a = ad.AnnData(np.zeros((1, 1)))
    a.uns["de"] = de
    out = methods.run("ora_hypergeom", a, None, de_key="de", lfc=2, min_size=10, directions="combined",
                      parts={"sets": False, "go": True, "reactome": True})
    go, rc = out.uns["ora_go"], out.uns["ora_reactome"]
    assert "ora" not in out.uns or isinstance(out.uns.get("ora"), dict)
    top_go = " ".join(go.head(10)["description"].str.lower())
    assert "chromosome segregation" in top_go and (go["padj"] < 0.05).all()
    assert "cell cycle" in rc.iloc[0]["description"].lower() and rc.iloc[0]["padj"] < 1e-6
    assert pd.api.types.is_numeric_dtype(go["fold_enrichment"]) and (go["fold_enrichment"] > 1).all()


def test_bulk_enrichment_figure_from_plot_data(tmp_path):
    """The enrichment big-card figure draws from plot_data alone (GSEA / TF / PROGENy bars, GSVA heatmap,
    GO and Reactome dot plots), keeps pretty pathway names and stays within the page height."""
    import pandas as pd

    from bioflow import recipes_bulk
    from bioflow.project import init_project
    proj = init_project("enr_fig", tmp_path)
    d = proj / "results" / "figures" / "plot_data" / "toy"
    d.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(3)
    hall = [f"HALLMARK_SET_{i}" for i in range(12)]
    bars = lambda names: pd.DataFrame({"term": names, "score": rng.normal(0, 2, len(names)),  # noqa: E731
                                       "padj": rng.uniform(0, 0.2, len(names))})
    bars([h.removeprefix("HALLMARK_") for h in hall]).to_csv(d / "gsea.csv", index=False)
    bars([f"TF{i}" for i in range(10)]).to_csv(d / "tf_activity.csv", index=False)
    bars(["MAPK", "PI3K", "EGFR", "TNFa"]).to_csv(d / "pathway_activity.csv", index=False)
    samples = [f"S{i}" for i in range(6)]
    hm = pd.DataFrame(rng.normal(size=(12, 6)), columns=samples)
    hm.insert(0, "pathway", [h.removeprefix("HALLMARK_") for h in hall])
    hm.to_csv(d / "sample_pathway_heatmap.csv", index=False)
    pd.DataFrame({"sample": samples, "condition": ["Sham"] * 3 + ["IR"] * 3}).to_csv(
        d / "sample_pathway_samples.csv", index=False)
    for stem in ("ora_go", "ora_reactome"):
        n = 12
        desc = [f"term number {i} with a fairly long description" for i in range(n)]
        dirn = ["up"] * 6 + ["down"] * 6
        ov = rng.integers(3, 30, n)
        pd.DataFrame({"term": [f"{t} ({x})" for t, x in zip(desc, dirn)], "score": rng.normal(size=n),
                      "padj": rng.uniform(1e-5, 0.05, n), "set": [f"ID:{i}" for i in range(n)], "description": desc,
                      "direction": dirn, "overlap": ov, "n_hits": 300, "gene_ratio": ov / 300,
                      "fold_enrichment": rng.uniform(1, 4, n)}).to_csv(d / f"{stem}.csv", index=False)
    out = recipes_bulk.bulk_enrichment_figure(proj, "toy")   # no GSEA curves saved: bars in panel a
    assert out.with_suffix(".png").exists()
    # with running-score curves saved (gsea_prerank does), panel a becomes the enrichment-score plot
    ranks = np.arange(200)
    rows, ticks, stats = [], [], []
    for i, h in enumerate(hall[:3]):
        es = np.sin(ranks / 200 * np.pi) * (0.5 if i < 2 else -0.4)
        rows += [("contrast", h, r, e) for r, e in zip(ranks, es)]
        ticks += [("contrast", h, int(r)) for r in rng.choice(200, 15, replace=False)]
        stats.append(("contrast", h, 1.8 if i < 2 else -1.5, es.max(), 1e-4, 1e-3, 15, 5))
    pd.DataFrame(rows, columns=["comparison", "pathway", "rank", "es"]).to_csv(d / "gsea_curves.csv", index=False)
    pd.DataFrame(ticks, columns=["comparison", "pathway", "rank"]).to_csv(d / "gsea_ticks.csv", index=False)
    pd.DataFrame(stats, columns=["comparison", "pathway", "nes", "es", "pvalue", "padj", "n_genes",
                                 "n_leading_edge"]).to_csv(d / "gsea_stats.csv", index=False)
    for f in ("tf_activity", "pathway_activity"):   # per-sample activity part: panels b, c become heatmaps
        t = pd.DataFrame(rng.normal(size=(4 if f == "pathway_activity" else 10, 6)), columns=samples)
        t.insert(0, "term", pd.read_csv(d / f"{f}.csv")["term"])
        t.to_csv(d / f"{f}_samples_heatmap.csv", index=False)
    pd.read_csv(d / "sample_pathway_samples.csv").to_csv(d / "activity_samples.csv", index=False)
    out = recipes_bulk.bulk_enrichment_figure(proj, "toy")
    from PIL import Image
    w, h = Image.open(out.with_suffix(".png")).size
    assert h / w < 247 / 183 + 0.01
