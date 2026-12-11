"""Known-answer toy tests for the bulk DE big card: edgeR QLF (promoted to verified) and the DESeq2 small cards."""
import shutil
import warnings

import numpy as np
import pytest

warnings.filterwarnings("ignore")

from bioflow import methods, rcall, toydata  # noqa: E402

pytestmark = pytest.mark.skipif(shutil.which("Rscript") is None or rcall.missing(["edgeR"]),
                                reason="needs Rscript with edgeR")


def test_edger_qlf_recovers_planted_genes():
    a = methods.run("bulk_qc_filter", toydata.make_bulk(n_per_group=4, n_background=300, seed=5))
    a = methods.run("bulk_edger_qlf", a, treated="IR", reference="Sham")
    de = a.uns["bulk_de"].set_index("gene")
    up, down = de.loc[toydata.BULK_UP], de.loc[toydata.BULK_DOWN]
    assert (up.padj < 0.05).mean() >= 0.9 and (down.padj < 0.05).mean() >= 0.9
    assert (up.log2FoldChange > 0).all() and (down.log2FoldChange < 0).all()
    assert abs(np.median(up.log2FoldChange) - toydata.BULK_LFC) < 0.35
    bg = de.drop(index=list(toydata.BULK_UP) + list(toydata.BULK_DOWN))
    assert (bg.padj.dropna() < 0.05).mean() <= 0.05


def test_edger_qlf_null_stays_calibrated():
    a = methods.run("bulk_qc_filter", toydata.make_bulk(n_per_group=4, n_background=300, seed=6, lfc=0,
                                                        same_composition=True))
    a = methods.run("bulk_edger_qlf", a, treated="IR", reference="Sham")
    assert (a.uns["bulk_de"].padj.dropna() < 0.05).mean() <= 0.05


def test_edger_qlf_refuses_without_contrast():
    a = methods.run("bulk_qc_filter", toydata.make_bulk(n_per_group=3, n_background=100))
    with pytest.raises(ValueError):
        methods.run("bulk_edger_qlf", a)


def test_deseq2_parts_hidden_batch_ihw_lrt():
    """Small cards of bulk_deseq2 (off by default): planted batches are absorbed by svaseq / RUVg factors,
    IHW keeps plain BH in padj_bh, LRT tests all levels of a three-group design."""
    if rcall.missing(["DESeq2", "sva", "RUVSeq", "IHW"]):
        pytest.skip("needs DESeq2, sva, RUVSeq, IHW")
    a = methods.run("bulk_qc_filter", toydata.make_bulk(n_per_group=4, n_background=300, seed=5, batches=True))
    base = methods.run("bulk_deseq2", a, treated="IR", reference="Sham")
    assert "parts" in base.uns["deseq2"] and base.uns["deseq2"]["parts"] == ["wald"]
    for method in ("svaseq", "ruvg"):
        b = methods.run("bulk_deseq2", a, treated="IR", reference="Sham", parts={"hidden_batch": True},
                        hidden_batch_method=method)
        assert b.uns["deseq2_hidden_factors"].shape == (8, 3)
        assert "condition" in b.uns["de_design"] and ("SV1" in b.uns["de_design"] or "W_1" in b.uns["de_design"])
        de = b.uns["bulk_de"].set_index("gene")
        assert (de.loc[toydata.BULK_UP].padj < 0.05).mean() >= 0.9
    c = methods.run("bulk_deseq2", a, treated="IR", reference="Sham", parts={"ihw": True})
    t = c.uns["bulk_de"]
    assert {"padj_bh", "ihw_weight"} <= set(t.columns)
    assert np.allclose(t.padj_bh, base.uns["bulk_de"].padj, equal_nan=True)
    from bioflow.refdata import make_three_group
    g = methods.run("bulk_qc_filter", make_three_group())
    d = methods.run("bulk_deseq2", g, treated="Drug", reference="Control", parts={"lrt": True})
    lrt = d.uns["bulk_de_lrt"].set_index("gene")
    assert len(lrt) == g.n_vars and (lrt.padj.dropna() < 0.05).sum() >= 30
    with pytest.raises(ValueError, match="3 or more condition levels"):
        methods.run("bulk_deseq2", a, treated="IR", reference="Sham", parts={"lrt": True})


def test_bulk_de_figure_panels(tmp_path):
    """The DE big-card figure: P value histogram, MA, volcano, heatmap, dispersion (DESeq2 data)."""
    from bioflow import recipes_bulk
    from bioflow.project import init_project
    proj = init_project("de_fig", tmp_path)
    a = methods.run("bulk_qc_filter", toydata.make_bulk(n_per_group=4, n_background=300, seed=5), proj, dataset="toy")
    methods.run("bulk_deseq2", a, proj, dataset="toy", treated="IR", reference="Sham")
    pd_dir = proj / "results" / "figures" / "plot_data" / "toy"
    for f in ("de_full", "de_heatmap", "de_samples", "dispersion"):
        assert (pd_dir / f"{f}.csv").exists(), f
    out = recipes_bulk.bulk_de_figure(proj, "toy")
    assert out.with_suffix(".png").exists()
