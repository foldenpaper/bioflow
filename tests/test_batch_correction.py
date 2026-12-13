"""bulk_batch_correction: planted batch shift removed with the condition kept, layers kept, refusal, figure."""
import pytest

from bioflow import methods, rcall


def _need(pk=("sva", "DESeq2", "variancePartition")):
    if rcall.missing(list(pk)):
        pytest.skip(f"R packages missing: {pk}")


def test_batch_correction_removes_planted_batch_keeps_condition():
    _need()
    import numpy as np
    from bioflow import refdata, toydata
    a = refdata.batch_toy()
    vst0 = np.asarray(a.layers["vst"]).copy()
    out = methods.run("bulk_batch_correction", a, None, n_cpus=1, parts={"pca": False})
    assert {"counts_combatseq", "vst_combatseq"} <= set(out.layers)
    assert np.allclose(np.asarray(out.layers["vst"]), vst0)                 # the original layer is untouched
    vp = out.uns["batch_varpart"]
    med = vp[vp["variable"] == "batch"].groupby("data")["fraction"].median()
    assert med["before"] > 0.1 and med["after"] < 0.5 * med["before"]
    planted = set(toydata.BULK_UP + toydata.BULK_DOWN)
    cond = vp[(vp["data"] == "after") & (vp["variable"] == "condition") & vp["gene"].isin(planted)]["fraction"]
    assert cond.median() > 0.3


def test_batch_correction_refuses_confounded_design():
    from bioflow import toydata
    a = methods.run("bulk_qc_filter", toydata.make_bulk(n_per_group=3, n_background=200), None)
    a.obs["batch"] = a.obs["condition"].astype(str).map({"Sham": "B1", "IR": "B2"})
    with pytest.raises(ValueError, match="confounded"):
        methods.run("bulk_batch_correction", a, None)


def test_batch_correction_refuses_block_confounded_and_single_sample_batch():
    from bioflow import refdata, toydata
    a = methods.run("bulk_qc_filter", refdata.make_three_group(n_per_group=4, n_background=150), None)
    conds = a.obs["condition"].astype(str).tolist()
    u = list(dict.fromkeys(conds))
    a.obs["batch"] = [("B3" if c == u[2] else f"B{1 + (i % 2)}") for i, c in enumerate(conds)]
    with pytest.raises(ValueError, match="confounded"):
        methods.run("bulk_batch_correction", a, None)
    b = methods.run("bulk_qc_filter", toydata.make_bulk(n_per_group=3, n_background=150), None)
    b.obs["batch"] = ["B1"] * (b.n_obs - 1) + ["B_single"]
    with pytest.raises(ValueError, match="at least 2 samples per batch"):
        methods.run("bulk_batch_correction", b, None)


def test_batch_figure(tmp_path):
    _need()
    from bioflow import recipes_bulk, refdata
    from bioflow.project import init_project
    proj = init_project("bc", tmp_path)
    methods.run("bulk_batch_correction", refdata.batch_toy(), proj, dataset="toy", n_cpus=1)
    out = recipes_bulk.bulk_batch_figure(proj, "toy")
    assert out.with_suffix(".png").exists()
