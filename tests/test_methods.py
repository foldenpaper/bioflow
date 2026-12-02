"""End-to-end runs of the verified method cards on synthetic data with known answers."""
import warnings

import pandas as pd
import pytest

pytest.importorskip("scanpy")
pytest.importorskip("decoupler")
pytest.importorskip("pydeseq2")

from bioflow import methods, toydata  # noqa: E402
from bioflow.project import init_project  # noqa: E402

warnings.filterwarnings("ignore")


@pytest.fixture(scope="module")
def sc_result(tmp_path_factory):
    proj = init_project("toy", tmp_path_factory.mktemp("p"))
    a = toydata.make_sc()
    a = methods.run("qc_mad_filtering", a, proj)
    a = methods.run("normalize_hvg_pca", a, proj)
    a = methods.run("leiden_marker_annotation", a, proj, markers=toydata.CELL_TYPES)
    a = methods.run("pseudobulk_deseq2", a, proj, treated="IR", reference="Sham")
    return proj, a


def test_qc_removes_planted_low_quality(sc_result):
    proj, a = sc_result
    assert a.obs["is_planted_low_quality"].sum() == 0
    assert a.n_obs > 0.85 * 1800
    assert (proj / "results/tables/qc_summary.csv").exists()


def test_annotation_recovers_cell_types(sc_result):
    _, a = sc_result
    acc = (a.obs["cell_type"].astype(str) == a.obs["true_cell_type"].astype(str)).mean()
    assert acc > 0.95


def test_pseudobulk_recovers_planted_de(sc_result):
    proj, _ = sc_result
    for (ct, gene), lfc in toydata.TRUTH.items():
        df = pd.read_csv(proj / f"results/tables/de_{ct}.csv").set_index("gene")
        assert df.loc[gene, "padj"] < 1e-6, (ct, gene)
        assert abs(df.loc[gene, "log2FoldChange"] - lfc) < 0.5, (ct, gene)
        assert df.loc[gene, "n_samples_treated"] == 3


def test_plot_data_written(sc_result):
    proj, _ = sc_result
    pd_dir = proj / "results/figures/plot_data"
    assert (pd_dir / "umap.csv").exists() and (pd_dir / "volcano_Kupffer.csv").exists()


def test_requires_blocks_bad_input():
    a = toydata.make_sc(cells_per_sample=50)
    with pytest.raises(ValueError, match="layers\\['counts'\\]"):
        methods.run("pseudobulk_deseq2", a, treated="IR", reference="Sham")
    a.layers["counts"] = a.X.copy()
    a.obs["cell_type"] = a.obs["true_cell_type"]
    one = a[a.obs["sample"].isin(["Sham_1", "IR_1"])].copy()
    with pytest.raises(ValueError, match="replicates"):
        methods.run("pseudobulk_deseq2", one, treated="IR", reference="Sham")


def test_spatial_stats_find_domains(tmp_path):
    pytest.importorskip("squidpy")
    import scanpy as sc
    proj = init_project("toy_spatial", tmp_path)
    s = toydata.make_spatial()
    s.layers["counts"] = s.X.copy()
    s = methods.run("normalize_hvg_pca", s, proj, batch_key=None, n_top_genes=200)
    sc.pp.neighbors(s, random_state=0)
    sc.tl.leiden(s, resolution=0.3, flavor="igraph", n_iterations=2, random_state=0)
    s = methods.run("squidpy_spatial_stats", s, proj, n_perms=20)
    ct = pd.crosstab(s.obs["true_domain"], s.obs["leiden"])
    assert (ct.max(axis=1) / ct.sum(axis=1)).min() > 0.95
    top = set(s.uns["moranI"].head(8).index)
    zon = {g for gs in toydata.ZONATION.values() for g in gs}
    assert len(top & zon) >= 6


def test_composite_figure_passes_checks(sc_result):
    import json
    from bioflow import plots
    from bioflow.figures import layout, save_figure
    proj, _ = sc_result
    fig, ax = layout("AC;B;DE", width="double", height_mm=175)
    plots.embedding(proj, ax=ax["A"], legend="on_data")
    plots.dotplot(proj, ax=ax["B"])
    plots.composition(proj, ax=ax["C"])
    plots.volcano(proj, "volcano_Kupffer", ax=ax["D"])
    plots.sample_expression(proj, "pseudobulk_Kupffer", genes=["Cxcl2", "Hmox1"], ax=ax["E"])
    save_figure(fig, proj / "results/figures/Figure1")
    chk = json.loads((proj / "results/figures/Figure1.check.json").read_text(encoding="utf-8"))
    assert chk["ok"], chk["issues"]
    letters = sorted(t.get_text() for t in fig.texts if t.get_gid() == "panel_letter")
    assert letters == list("abcde")
    assert abs(fig.get_figwidth() * 25.4 - 183) < 0.5


def test_annotated_object_survives_shared_roundtrip(tmp_path):
    """The object a sub-topic reuses (bioflow.shared) must still feed the topic's own DE."""
    from bioflow import shared
    from bioflow.project import new_topic
    prog = init_project("prog", tmp_path)
    a = toydata.make_sc()
    a = methods.run("qc_mad_filtering", a, prog, dataset="D")
    a = methods.run("normalize_hvg_pca", a, prog, dataset="D")
    a = methods.run("leiden_marker_annotation", a, prog, dataset="D", markers=toydata.CELL_TYPES)
    assert shared.store(prog, "D", "annotated", "s1", a, {"x": 1})
    t = new_topic(prog, "sub", slug="sub")
    b = shared.restore(t, "D", "annotated", "s1")
    assert list(b.obs["cell_type"]) == list(a.obs["cell_type"])
    b = methods.run("pseudobulk_deseq2", b, t, dataset="D", treated="IR", reference="Sham")
    assert b.uns["pseudobulk_de"]


def test_enrichmap_spatial_scoring_planted_and_null(tmp_path):
    pytest.importorskip("enrichmap")
    import scanpy as sc
    from bioflow import bench_cases

    proj = init_project("toy_enrichmap", tmp_path)
    s = toydata.make_spatial()
    sc.pp.normalize_total(s, target_sum=1e4)
    sc.pp.log1p(s)
    sets = {**toydata.ZONATION, "RANDOM_SET": [f"Gene{i:04d}" for i in range(0, 10)]}
    out = methods.run(
        "enrichmap_spatial_scoring",
        s,
        proj,
        gene_sets=sets,
        n_control_sets=100,
        compute_q_vals=True,
        group_key="true_domain",
        treated="pericentral",
        reference="periportal",
        seed=0,
    )
    assert {"pericentral_score", "periportal_score", "pericentral_q", "periportal_q"} <= set(out.obs.columns)
    assert (proj / "results/tables/enrichmap_summary.csv").exists()
    assert (proj / "results/tables/enrichmap_region_stats.csv").exists()
    assert (proj / "results/figures/plot_data/enrichmap_region_stats.csv").exists()

    reg = out.uns["enrichmap"]["region_stats"].set_index("signature")
    assert reg.loc["pericentral", "auroc"] >= 0.95
    assert reg.loc["periportal", "auroc"] <= 0.05  # periportal is higher in reference (periportal) than pericentral
    summary = out.uns["enrichmap"]["summary"].set_index("signature")
    assert summary.loc[["pericentral", "periportal"], "moran_i"].mean() >= 0.70

    null_res = bench_cases.REGISTRY["enrichmap_spatial_null_trap"]["fn"]({}, tmp_path / "null_trap", {})
    assert null_res["false_positive_q05_share"] <= 0.05


def test_faceted_group_boxplot_planted_and_trap(tmp_path):
    import numpy as np
    pytest.importorskip("scipy")
    from bioflow import bench_cases
    from types import SimpleNamespace

    planted = bench_cases.REGISTRY["faceted_boxplot_planted_contrast"]["fn"]({}, tmp_path / "planted", {})
    assert planted["up_auroc"] >= 0.95
    assert planted["down_auroc"] <= 0.05
    assert planted["null_min_pvalue"] >= 0.05
    assert planted["figure_check_ok"] == 1.0
    assert planted["outputs_written"] == 1.0

    trap = bench_cases.REGISTRY["faceted_boxplot_null_and_trap"]["fn"]({}, tmp_path / "trap", {})
    assert trap["false_positive_fdr05_rate"] <= 0.05
    assert trap["single_group_refused"] == 1.0

    # Also test stacked multi-method mode end-to-end
    rng = np.random.default_rng(11)
    rows = []
    for sl in ("S1", "S2"):
        for grp in ("Control", "Injury"):
            s = 1.8 if grp == "Injury" else 0.0
            for i in range(60):
                rows.append({
                    "id": f"{sl}_{grp}_{i}",
                    "sample": sl,
                    "region": grp,
                    "m1_a": float(rng.normal(s, 0.8)),
                    "m1_b": float(rng.normal(s * 0.7, 0.8)),
                    "m2_a": float(rng.normal(s * 0.9, 0.8)),
                    "m2_b": float(rng.normal(s * 0.6, 0.8)),
                })
    obs = pd.DataFrame(rows).set_index("id")
    obj = SimpleNamespace(obs=obs, obs_names=obs.index, uns={}, n_obs=len(obs), n_vars=0)
    proj = init_project("toy_multi_box", tmp_path / "multi")
    out = methods.run(
        "faceted_group_boxplot",
        obj,
        proj,
        group_key="region",
        row_key="sample",
        reference="Control",
        method_scores={
            "MethodA": {"FeatA": "m1_a", "FeatB": "m1_b"},
            "MethodB": {"FeatA": "m2_a", "FeatB": "m2_b"},
        },
        figure_name="multi_box_check",
        prefix="multi_box",
    )
    info = out.uns["multi_box"]
    assert info["check_ok"] is True
    assert info["check_issues"] == []
    assert (proj / "results/figures/multi_box_check.png").exists()
    assert (proj / "results/figures/multi_box_check.pdf").exists()
    assert set(info["stats"]["method"].unique()) == {"MethodA", "MethodB"}


def test_pseudobulk_refuses_confounded_covariate(sc_result):
    _, a = sc_result
    a = a.copy()
    a.obs["batch"] = a.obs["condition"]
    with pytest.raises(ValueError, match="confounded"):
        methods.run("pseudobulk_deseq2", a, treated="IR", reference="Sham", covariates=["batch"])

