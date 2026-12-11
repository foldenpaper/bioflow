"""Known-answer toy tests that promote bulk_edger_qlf (R edgeR QL pipeline) to verified."""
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
