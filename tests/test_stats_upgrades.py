from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from bioflow import bench_cases, draft, methods, plan, recipes, report


def test_composition_planted_confounded_and_depth_invariant(tmp_path):
    pytest.importorskip("anndata")
    from bioflow.project import init_project

    a = bench_cases._composition_fixture(ratio=5)
    # Add Unassigned cells skewed toward B; they must be excluded from simplex shares.
    import anndata as ad

    extra_obs = pd.DataFrame(
        {"sample": ["B0"] * 120, "condition": ["B"] * 120, "cell_type": ["Unassigned"] * 120},
        index=[f"unassigned_{i}" for i in range(120)],
    )
    extra = ad.AnnData(np.zeros((120, a.n_vars), dtype=np.float32), obs=extra_obs, var=a.var.copy())
    combined = ad.concat([a, extra], join="outer")

    p = init_project("composition", tmp_path)
    methods.run("composition_clr_limma", combined, p, dataset="ds", reference="A", treated="B")
    result = pd.read_csv(p / "results/tables/ds/composition_test.csv").set_index("cell_type")
    assert "Unassigned" not in result.index
    assert result.loc["type0", "log2fc_clr"] > 1 and result.loc["type0", "padj"] < 0.05
    assert result.drop("type0").log2fc_clr.abs().max() < 1
    assert result.n_samples_treated.eq(6).all() and result.n_samples_reference.eq(6).all()
    assert (p / "results/figures/plot_data/ds/composition_test.csv").is_file()

    # 10x capture-depth difference with identical true proportions produces 0 false positives
    depth_metrics = bench_cases.composition_depth_confounded_null({}, tmp_path / "bench_depth", {})
    assert depth_metrics["false_positives"] == 0.0 and depth_metrics["max_zero_type_shift"] < 0.05

    a.obs["batch"] = a.obs["condition"]
    with pytest.raises(ValueError, match="confounded"):
        methods.run("composition_clr_limma", a, reference="A", treated="B", covariates=["batch"])


def test_design_paired_donors_continuous_and_unused_group():
    pytest.importorskip("scipy")
    from bioflow.omics import sample_design

    obs = pd.DataFrame(
        {
            "sample": list("abcdefg"),
            "group": ["A", "A", "A", "B", "B", "B", "C"],
            "donor": [1, 2, 3, 1, 2, 3, np.nan],
            "age": [21.5, 34.0, 48.2, 23.1, 37.5, 51.0, np.nan],
            "constant": ["one"] * 6 + [np.nan],
        }
    )
    meta, X, formula, dropped = sample_design(obs, "sample", "group", "B", "A", ["constant", "donor"])
    assert np.linalg.matrix_rank(X) == 4 and formula == "~donor + group" and dropped == ["constant"]

    meta_c, X_c, formula_c, _ = sample_design(obs, "sample", "group", "B", "A", ["age"])
    assert X_c.shape == (6, 3) and formula_c == "~age + group"
    assert pd.api.types.is_float_dtype(meta_c["age"])

    with pytest.raises(ValueError, match="constant within"):
        sample_design(pd.concat([obs.iloc[:6], obs.iloc[:1].assign(donor=4)]), "sample", "group", "B", "A", ["donor"])


def test_pseudobulk_skips_rank_deficient_rare_cell_type_only(tmp_path):
    pytest.importorskip("decoupler")
    pytest.importorskip("pydeseq2")
    import anndata as ad
    from bioflow import toydata
    from bioflow.project import init_project

    a = toydata.make_sc()
    a.obs["cell_type"] = a.obs["true_cell_type"].astype(str)
    # Assign crossed batch across the 6 samples (S1-S3 Sham, S4-S6 IR)
    sample_names = sorted(a.obs["sample"].unique())
    sham_s = [s for s in sample_names if (a.obs.loc[a.obs["sample"] == s, "condition"] == "Sham").all()]
    ir_s = [s for s in sample_names if (a.obs.loc[a.obs["sample"] == s, "condition"] == "IR").all()]
    bmap = {sham_s[0]: "B1", sham_s[1]: "B1", sham_s[2]: "B2", ir_s[0]: "B1", ir_s[1]: "B2", ir_s[2]: "B2"}
    a.obs["batch"] = a.obs["sample"].map(bmap)

    # Add a rare cell type present only in B1 for Sham (2 samples) and B2 for IR (2 samples) -> confounded!
    rare_samples = [sham_s[0], sham_s[1], ir_s[1], ir_s[2]]
    rng = np.random.default_rng(7)
    rare_rows = []
    for s in rare_samples:
        cond = "Sham" if s in sham_s else "IR"
        for i in range(15):
            rare_rows.append({"sample": s, "condition": cond, "batch": bmap[s], "cell_type": "RareConfounded"})
    rare_obs = pd.DataFrame(rare_rows, index=[f"rare_{i}" for i in range(len(rare_rows))])
    rare_counts = rng.poisson(5.0, size=(len(rare_rows), a.n_vars)).astype(np.float32)
    rare = ad.AnnData(rare_counts.copy(), obs=rare_obs, var=a.var.copy())
    merged = ad.concat([a, rare], join="outer")
    merged.layers["counts"] = merged.X.copy()

    p = init_project("pb_rare", tmp_path)
    out = methods.run(
        "pseudobulk_deseq2", merged, p, dataset="D", treated="IR", reference="Sham", covariates=["batch"]
    )
    assert out.uns["pseudobulk_de"]
    assert "RareConfounded" not in out.uns["pseudobulk_de"]
    skipped = pd.read_csv(p / "results/tables/D/de_skipped.csv")
    assert "RareConfounded" in set(skipped["cell_type"])


def test_contrast_blocks_prepare_once(tmp_path):
    pytest.importorskip("anndata")
    a = bench_cases._composition_fixture()
    c = dict(name="forward", key="condition", treated="B", reference="A")
    d = dict(id="x", samples=[], steps=[], params={}, contrasts=[c])
    assert plan.contrast_blocks({"datasets": [d]})[0]["id"] == "x"
    d["contrasts"].append(dict(c, name="reverse", treated="A", reference="B"))
    blocks = plan.contrast_blocks({"datasets": [d]})
    assert [b["id"] for b in blocks] == ["x__forward", "x__reverse"]
    calls, ctx = [], {}

    def prep():
        calls.append(1)
        folder = tmp_path / "results/tables/x__forward"
        folder.mkdir(parents=True)
        (folder / "qc.csv").write_text("value\n1\n", encoding="utf-8")
        return a

    first, second = [recipes.contrast_prefix(tmp_path, b, ctx, prep) for b in blocks]
    assert calls == [1] and first is not second and first.n_obs == second.n_obs
    assert (tmp_path / "results/tables/x__reverse/qc.csv").read_text(encoding="utf-8") == "value\n1\n"
    with pytest.raises(ValueError, match="unique"):
        plan.contrast_blocks({"datasets": [{**d, "contrasts": [{**c, "name": "../x"}]}]})


def test_bulk_reversed_contrasts_share_qc_and_pass_report(tmp_path, monkeypatch):
    pytest.importorskip("decoupler")
    pytest.importorskip("pydeseq2")
    from bioflow import recipes_bulk, toydata
    from bioflow.project import init_project

    a = toydata.make_bulk()
    p = init_project("bulk", tmp_path)
    path = tmp_path / "counts.tsv"
    a.to_df().T.rename_axis("gene").to_csv(path, sep="\t")
    c = dict(key="condition", name="forward", treated="IR", reference="Sham")
    block = dict(
        id="bulk",
        gse="local",
        recipe="bulk_condition",
        modality="bulk RNA-seq",
        counts={"source": "table", "url": str(path)},
        params={},
        contrasts=[c, dict(c, name="reverse", treated="Sham", reference="IR")],
        steps=[
            dict(step="de", card="bulk_deseq2"),
            *[dict(step=step, card=None) for step in ("activity", "enrichment", "deconvolution")],
        ],
        samples=a.obs[["sample", "condition"]].to_dict("records"),
    )
    doc = dict(status="approved", datasets=[block])
    import yaml

    (p / "plan.yaml").write_text(yaml.safe_dump(doc), encoding="utf-8")
    calls, loader = [], recipes_bulk.load_bulk

    def counted(*args):
        calls.append(1)
        return loader(*args)

    monkeypatch.setattr(recipes_bulk, "load_bulk", counted)
    out = recipes.run_plan(p, doc, data_dir=tmp_path, reflect=False)
    assert set(out) == {"bulk__forward", "bulk__reverse"} and calls == [1]
    f, r = [pd.read_csv(p / "results/tables" / name / "de.csv").set_index("gene") for name in ("bulk__forward", "bulk__reverse")]
    assert np.allclose(f.log2FoldChange, -r.log2FoldChange, atol=1e-5)
    rep = draft.draft_report(p)
    checks = report.check_all(p, rep)
    assert all(v == [] for v in checks.values()), checks
