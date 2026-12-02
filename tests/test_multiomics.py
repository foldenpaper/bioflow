from __future__ import annotations

import pandas as pd
import pytest

from bioflow import bench_cases, methods, toydata


@pytest.mark.parametrize(
    "mode", ["multiomics_concordance", "multiomics_joint_pca", "target_prioritization"]
)
def test_known_answers_and_refusals(tmp_path, mode):
    pytest.importorskip("anndata")
    pytest.importorskip("sklearn")
    assert bench_cases._paired(tmp_path, mode, False) == {"known_answer": 1.0}
    assert bench_cases._paired(tmp_path, mode, True) == {"refused": 1.0}


def test_multiomics_contrast_guard_and_negative_penalty_ranking():
    pytest.importorskip("anndata")
    pytest.importorskip("sklearn")
    assays = toydata.make_multiomics()
    rna, prot = assays["RNA"], assays["Proteomics"]

    # Missing contrast metadata on both objects must not pass via None == None
    rna_no_c, prot_no_c = rna.copy(), prot.copy()
    rna_no_c.uns.pop("contrast")
    prot_no_c.uns.pop("contrast")
    with pytest.raises(ValueError, match="contrast"):
        methods.run("multiomics_concordance", rna_no_c, other=prot_no_c)

    # Joint PCA outputs condition column and BH padj
    methods.run("multiomics_joint_pca", rna, blocks={"protein": prot, "metab": assays["Metabolomics"]}, permutations=29)
    assert "condition" in rna.uns["joint_pca"].columns
    assert "padj" in rna.uns["joint_rv"].columns

    # Target prioritization: negative safety penalty ranks BELOW unmeasured (0.0), never #1
    a = assays["RNA"].copy()
    a.uns["de"] = pd.DataFrame(
        {
            "gene": ["G_toxic", "G_neutral", "G_supported"],
            "log2FoldChange": [2.0, 2.0, 2.0],
            "padj": [0.001, 0.001, 0.001],
            "n_samples_treated": [4, 4, 4],
            "n_samples_reference": [4, 4, 4],
        }
    )
    methods.run(
        "target_prioritization",
        a,
        evidence={"safety": {"G_toxic": -5.0, "G_supported": 2.0}},
        weights={"de": 1.0, "safety": 2.0},
    )
    order = a.uns["target_scores"]["gene"].tolist()
    assert order == ["G_supported", "G_neutral", "G_toxic"]
