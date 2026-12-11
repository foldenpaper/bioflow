"""Bulk RNA-seq cards on synthetic data with known answers (toydata.make_bulk)."""
import warnings

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("decoupler")
pytest.importorskip("pydeseq2")

from bioflow import methods, toydata  # noqa: E402
from bioflow.project import init_project  # noqa: E402

warnings.filterwarnings("ignore")


@pytest.fixture(scope="module")
def bulk(tmp_path_factory):
    proj = init_project("bulk", tmp_path_factory.mktemp("p"))
    a = toydata.make_bulk(n_per_group=4, outlier=True)
    a = methods.run("bulk_qc_filter", a, proj, parts={"rpca_outlier": True})
    a = methods.run("bulk_deseq2", a, proj, treated="IR", reference="Sham", exclude_samples=["Sham_1"])
    return proj, a


def test_bulk_qc_flags_planted_outlier(bulk):
    proj, a = bulk
    q = pd.read_csv(proj / "results/tables/qc_summary.csv").set_index("sample")
    assert "robust PCA outlier" in q.loc["Sham_1", "flag"]
    assert q.drop("Sham_1")["flag"].fillna("").eq("").all()
    assert a.uns["bulk_qc"]["genes_after"] < a.uns["bulk_qc"]["genes_before"]
    assert (proj / "results/figures/plot_data/pca.csv").exists()


def test_bulk_deseq2_recovers_planted_de(bulk):
    proj, _ = bulk
    de = pd.read_csv(proj / "results/tables/de.csv").set_index("gene")
    up = de.loc[toydata.BULK_UP]
    down = de.loc[toydata.BULK_DOWN]
    assert (up.padj < 0.05).mean() > 0.9 and (down.padj < 0.05).mean() > 0.9
    assert abs(up.log2FoldChange.median() - toydata.BULK_LFC) < 0.3
    assert abs(down.log2FoldChange.median() + toydata.BULK_LFC) < 0.3
    other = de.drop(toydata.BULK_UP + toydata.BULK_DOWN + list(toydata.CELL_TYPES["Neutrophil"]), errors="ignore")
    bg = other[other.index.str.startswith("Gene")]
    assert (bg.padj < 0.05).mean() < 0.05  # few false positives
    assert de["n_samples_reference"].iloc[0] == 3  # the excluded sample is out


def test_bulk_deseq2_with_batch_covariate(tmp_path):
    a = toydata.make_bulk(n_per_group=4, batches=True, seed=5)
    a = methods.run("bulk_qc_filter", a)
    a = methods.run("bulk_deseq2", a, treated="IR", reference="Sham", covariates=["batch"])
    assert a.uns["de_design"] == "~batch + condition"
    de = a.uns["bulk_de"].set_index("gene")
    assert (de.loc[toydata.BULK_UP].padj < 0.05).mean() > 0.8


def test_bulk_wilcoxon_large_n(tmp_path):
    a = toydata.make_bulk(n_per_group=10, seed=3)
    a = methods.run("bulk_qc_filter", a)
    with pytest.raises(ValueError, match="biological replicates"):
        methods.run("bulk_wilcoxon", toydata.make_bulk(n_per_group=4)[:, :50].copy(),
                    treated="IR", reference="Sham")
    a = methods.run("bulk_wilcoxon", a, treated="IR", reference="Sham")
    de = a.uns["bulk_de"].set_index("gene")
    assert (de.loc[toydata.BULK_UP].padj < 0.05).mean() > 0.9
    assert (de.loc[toydata.BULK_UP].log2FoldChange > 0).all()


def test_gsea_finds_planted_set(bulk):
    proj, a = bulk
    a = methods.run("gsea_prerank", a, proj, gene_sets=toydata.BULK_SETS, tmin=5, times=500)
    t = pd.read_csv(proj / "results/tables/gsea.csv").set_index("set")
    assert t.loc["IR_RESPONSE", "score"] > 0 and t.loc["IR_RESPONSE", "padj"] < 0.05
    assert t.loc["IR_REPRESSED", "score"] < 0 and t.loc["IR_REPRESSED", "padj"] < 0.05
    assert t.loc["RANDOM_SET", "padj"] > 0.05


def test_gsea_prerank_no_double_bh():
    """fgsea p values are raw and padj is one BH pass over the sets (no double BH)."""
    import anndata as ad
    from bioflow import enrich, gate, rcall
    if rcall.missing(["fgsea"]):
        pytest.skip("R fgsea not installed")

    rng = np.random.default_rng(42)
    genes = [f"G{i}" for i in range(500)]
    stat_vals = rng.normal(size=500)
    sets = {}
    for s_i, boost in enumerate([3.5, 2.5, 2.0, 1.5, 0.2, -0.1, 0.0, 0.1, -0.2, 0.05]):
        gs = genes[s_i * 15 : s_i * 15 + 15]
        stat_vals[s_i * 15 : s_i * 15 + 15] += boost
        sets[f"S{s_i}"] = gs

    a = ad.AnnData(X=np.zeros((2, len(genes))))
    a.uns["bulk_de"] = pd.DataFrame({"gene": genes, "stat": stat_vals})
    a = methods.run("gsea_prerank", a, gene_sets=sets, tmin=5, seed=0)
    t = a.uns["gsea"].set_index("set")
    assert (t.loc[["S0", "S1", "S2", "S3"], "score"] > 0).all()
    # Single-pass BH of raw permutation pvalue matches padj, and raw pvalue < padj on enriched sets
    assert np.allclose(t["padj"].to_numpy(), enrich.bh(t["pvalue"].to_numpy()), atol=1e-6)
    assert (t.loc[["S0", "S1", "S2", "S3"], "pvalue"] < t.loc[["S0", "S1", "S2", "S3"], "padj"]).all()
    # Passes gate multiple-testing check cleanly with zero blocks
    issues = gate.check_multiple_testing(de={}, enr={"gsea": t.reset_index()})
    assert [x for x in issues if x["severity"] == "block"] == []


def test_tf_activity_finds_planted_regulator(bulk):
    proj, a = bulk
    a = methods.run("tf_pathway_activity", a, proj, tf_net=toydata.BULK_NET, pathway_net=None)
    t = pd.read_csv(proj / "results/tables/tf_activity.csv").set_index("source")
    assert t.loc["TF_IR", "score"] > 0 and t.loc["TF_IR", "padj"] < 0.01
    assert t.loc["TF_NULL", "padj"] > 0.05
    # part samples: the same ULM per sample on the vst layer; the planted TF separates the conditions
    ps = pd.read_csv(proj / "results/tables/tf_activity_per_sample.csv").set_index("sample")
    assert a.uns["tf_pathway_activity"]["parts"] == ["contrast", "samples"]
    cond = a.obs.set_index(a.obs_names.astype(str))["condition"].reindex(ps.index)
    assert ps.loc[cond == "IR", "TF_IR"].min() > ps.loc[cond == "Sham", "TF_IR"].max()
    hm = pd.read_csv(proj / "results/figures/plot_data/tf_activity_samples_heatmap.csv")
    assert hm["term"].iloc[0] == "TF_IR" and hm.shape[1] == a.n_obs + 1
    b = methods.run("tf_pathway_activity", a, None, tf_net=toydata.BULK_NET, pathway_net=None,
                    parts={"samples": False})
    assert b.uns["tf_pathway_activity"]["parts"] == ["contrast"]


def test_tf_activity_no_double_bh(tmp_path):
    """decoupler>=2.0 dc.mt.ulm() already returns BH FDR; verify raw pvalue and single-pass padj."""
    import anndata as ad
    from bioflow import enrich

    rng = np.random.default_rng(123)
    n_genes = 520
    genes = [f"G{i}" for i in range(n_genes)]
    stat_vals = rng.normal(size=n_genes)
    # Include exact-zero entries so empty=True column dropping inside decoupler is exercised
    stat_vals[-20:] = 0.0
    net_dict = {}
    # 5 moderately enriched regulators + 15 null regulators (20 total)
    for r in range(20):
        targets = genes[r * 20 : r * 20 + 20]
        if r < 5:
            stat_vals[r * 20 : r * 20 + 20] += 1.05
        net_dict[f"TF_{r:02d}"] = {g: 1.0 for g in targets}

    a = ad.AnnData(X=np.zeros((2, n_genes)))
    a.uns["bulk_de"] = pd.DataFrame({"gene": genes, "stat": stat_vals})
    a = methods.run("tf_pathway_activity", a, tf_net=net_dict, pathway_net=None, tmin=5)
    t = a.uns["tf_activity"].set_index("source")

    # 1. padj must match single-pass BH of raw pvalue (no double-BH distortion)
    single_bh = enrich.bh(t["pvalue"].to_numpy())
    assert np.allclose(t["padj"].to_numpy(), single_bh, atol=1e-5)
    # 2. Raw pvalue must be strictly smaller than BH padj for the top regulator
    assert t.iloc[0]["pvalue"] < t.iloc[0]["padj"]
    # 3. Planted moderate regulators survive single-pass BH (< 0.05) and would have been inflated by double-BH
    planted_padj = t.loc[[f"TF_{r:02d}" for r in range(5)], "padj"]
    assert (planted_padj < 0.05).all()
    assert (enrich.bh(t["padj"].to_numpy()) > t["padj"].to_numpy() + 1e-4).any()


def test_deconvolution_recovers_fractions(bulk):
    proj, a = bulk
    ref = toydata.make_sc(cells_per_sample=150)
    ref.obs["cell_type"] = ref.obs["true_cell_type"]
    ref.layers["counts"] = ref.X.copy()
    a = methods.run("bulk_deconvolution_nnls", a, proj, reference=ref)
    F = a.obsm["cell_fractions"]
    truth = a.obs[[f"frac_{c}" for c in F.columns]].values
    est = F.values
    keep = ~a.obs["is_planted_outlier"].values
    r = np.corrcoef(truth[keep].ravel(), est[keep].ravel())[0, 1]
    assert r > 0.95
    assert np.abs(truth[keep] - est[keep]).mean() < 0.03
    d = pd.read_csv(proj / "results/tables/deconvolution.csv")
    m = d.groupby(["condition", "cell_type"])["fraction"].mean()
    assert m["IR", "Neutrophil"] > m["Sham", "Neutrophil"] + 0.1


BULK_SOFT = "^SERIES = GSE9\n!Series_title = Toy liver IR bulk\n" \
    "!Series_supplementary_file = ftp://x/GSE9_raw_counts.tsv.gz\n" + "".join(
        f"^SAMPLE = GSM9{i}\n!Sample_title = {cond}_{k}\n!Sample_organism_ch1 = Mus musculus\n"
        f"!Sample_characteristics_ch1 = treatment: {'sham operation' if cond == 'Sham' else 'ischemia reperfusion'}\n"
        f"!Sample_library_strategy = RNA-Seq\n!Sample_supplementary_file_1 = NONE\n"
        for i, (cond, k) in enumerate([(c, k) for c in ("Sham", "IR") for k in range(1, 5)]))


def test_bulk_profile_plan_run_report(tmp_path):
    from bioflow import draft, geo, plan, recipes, report

    prof = geo.profile("GSE9", organism="Mus musculus", text=BULK_SOFT)
    g = prof.groups["bulk RNA-seq"]
    assert g["readiness"] == "ready" and g["counts"]["source"] == "series"
    assert g["replicates"] == {"sham operation": 4, "ischemia reperfusion": 4}
    proj = tmp_path / "proj"
    proj.mkdir()
    plan.draft(proj, ["GSE9"], organism="Mus musculus", profiles={"GSE9": prof})
    P = plan.load(proj)
    d = P["datasets"][0]
    assert d["recipe"] == "bulk_condition" and d["contrast"] == {"key": "condition", "reference": "Sham",
                                                                  "treated": "IR"}
    assert [s["card"] for s in d["steps"]] == ["bulk_qc_filter", "bulk_deseq2", "gsea_prerank",
                                               "tf_pathway_activity", None]
    a = toydata.make_bulk(n_per_group=4)  # write the table the plan points to
    table = tmp_path / "GSE9_raw_counts.tsv"
    pd.DataFrame(a.X.T.astype(int), index=a.var_names, columns=a.obs_names).rename_axis("gene_id") \
        .to_csv(table, sep="\t")
    d["counts"]["url"] = str(table)
    d["params"]["enrichment"] = {"gene_sets": toydata.BULK_SETS, "tmin": 5, "times": 300}
    d["params"]["activity"] = {"tf_net": toydata.BULK_NET, "pathway_net": None}
    P["status"] = "approved"
    P["hypothesis"] = [{"gene": toydata.BULK_UP[0], "measure": "expression", "direction": "up"}]
    assert plan.check(P, proj) == []
    out = recipes.run_plan(proj, P, data_dir=tmp_path / "data")
    s = out["GSE9_bulk"]
    assert s["n_samples"] == 8 and s["de"]["up"] >= 25 and s["de"]["down"] >= 25
    assert "IR_RESPONSE" in s["gsea"]["up"] and "TF_IR" in s["tf"]["up"]
    assert (proj / "results/figures/Figure_GSE9_bulk.png").exists()
    rep = draft.draft_report(proj)
    text = rep.read_text(encoding="utf-8")
    assert "PyDESeq2" in text and "IR_RESPONSE" in text
    assert report.check_all(proj, rep) == {k: [] for k in report.check_all(proj, rep)}


def test_crossed_tissue_becomes_covariate():
    from bioflow import geo, plan

    soft = BULK_SOFT.replace("!Sample_library_strategy", "!Sample_characteristics_ch1 = tissue: TISSUE\n"
                             "!Sample_library_strategy")
    parts = soft.split("^SAMPLE")
    parts = [parts[0]] + [p.replace("TISSUE", "liver" if i % 2 else "kidney") for i, p in enumerate(parts[1:])]
    prof = geo.profile("GSE9", organism="Mus musculus", text="^SAMPLE".join(parts))
    g = prof.groups["bulk RNA-seq"]
    assert set(plan.crossed_factors(g)) == {"tissue"}
    b = plan._dataset_block(prof, "bulk RNA-seq")
    assert b["params"]["de"]["covariates"] == ["tissue"]
    assert "~ tissue + condition" in b["steps"][1]["why"]


def test_layout_aspects_keep_panel_proportions():
    from bioflow.figures import layout
    fig, ax = layout("AB;C", aspects={"A": 1.0, "B": 2.0, "C": 1.0})
    fig.canvas.draw()
    for k, a in (("A", 1.0), ("B", 2.0), ("C", 1.0)):
        bb = ax[k].get_window_extent()
        assert abs(bb.width / bb.height - a) < 0.02
    # a lone square panel is not stretched across the page: the rest of the row stays empty
    assert ax["C"].get_window_extent().width < 0.6 * fig.bbox.width


def test_bulk_qc_figure_one_panel_per_part(tmp_path):
    from bioflow import recipes_bulk
    proj = init_project("qcfig", tmp_path)
    a = toydata.make_bulk(n_per_group=4, outlier=True, seed=3)
    methods.run("bulk_qc_filter", a, proj, dataset="toy", parts={"rpca_outlier": True})
    out = recipes_bulk.bulk_qc_figure(proj, "toy")
    assert out.with_suffix(".png").exists()
    pdir = proj / "results/figures/plot_data/toy"
    assert {"qc_samples.csv", "vst_distribution.csv", "rpca_outlier_map.csv"} <= {p.name for p in pdir.iterdir()}
