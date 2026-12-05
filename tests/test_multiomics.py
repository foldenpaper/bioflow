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


def _layer(id_, modality, recipe, samples, organism="Mus musculus"):
    return {"id": id_, "modality": modality, "recipe": recipe, "organism": organism,
            "samples": [{"sample": s} for s in samples],
            "steps": [{"step": "de", "card": "bulk_deseq2" if recipe == "bulk_condition" else "limma_moderated_t"}]}


def test_joint_steps_only_with_two_omics_layers():
    from bioflow import rules

    samples = [f"S{i:02}" for i in range(24)]
    rna = _layer("R", "bulk RNA-seq", "bulk_condition", samples)
    prot = _layer("P", "proteomics", "omics_condition", samples)
    assert rules.joint_steps([rna]) == []
    assert rules.joint_steps([rna, {**rna, "id": "R2"}]) == []  # same layer twice: nothing to compare across
    steps = {s["step"]: s["card"] for s in rules.joint_steps([rna, prot])}
    assert steps == {"concordance": "multiomics_concordance", "joint_pca": "multiomics_joint_pca",
                     "targets": "target_prioritization", "docking": None}
    other = _layer("P", "proteomics", "omics_condition", [f"P{i}" for i in range(24)])
    assert {s["step"]: s["card"] for s in rules.joint_steps([rna, other])}["joint_pca"] is None
    rat = _layer("P", "proteomics", "omics_condition", samples, organism="Rattus norvegicus")
    assert rules.joint_steps([rna, rat]) == []


def test_run_joint_on_matched_layers(tmp_path):
    pytest.importorskip("anndata")
    pytest.importorskip("sklearn")
    from bioflow import rules
    from bioflow.project import init_project
    from bioflow.recipes_joint import run_joint

    assays = toydata.make_multiomics()
    rna, prot = assays["RNA"], assays["Proteomics"]
    for a in (rna, prot):
        a.obs["sample"] = a.obs_names
    samples = list(rna.obs_names)
    datasets = [_layer("R", "bulk RNA-seq", "bulk_condition", samples),
                _layer("P", "proteomics", "omics_condition", samples)]
    plan = {"seed": 0, "datasets": datasets,
            "joint": {"steps": rules.joint_steps(datasets), "params": {"targets": {"top": 5}}}}
    ctx = {"adata": {"R": rna, "P": prot},
           "de": {"R": {"all": rna.uns["de"]}, "P": {"all": prot.uns["de"]}},
           "contrast": {"R": {"treated": "B", "reference": "A"}, "P": {"treated": "B", "reference": "A"}}}
    proj = init_project("joint_toy", tmp_path)
    out = run_joint(proj, plan, ctx)
    # Proteomics flips every other pair of features, so half agree in direction
    assert out["concordance"]["R vs P"]["n_shared"] == 60
    assert out["joint_pca"]["samples"] == 24
    assert out["targets"]["primary"] == "R" and out["targets"]["evidence"] == ["agree_P"]
    # top targets change in both layers in the same direction (G0, G1, G4, G5, ... agree; G2, G3 conflict)
    agree = {f"G{i}" for i in range(60) if i % 4 in (0, 1)}
    assert set(out["targets"]["top"][:5]) <= agree
    assert (proj / "results/tables/joint/multiomics_concordance.csv").exists()
    assert (proj / "results/tables/joint/target_scores.csv").exists()

    ctx["contrast"]["P"] = {"treated": "C", "reference": "A"}  # different contrast: no joint step runs
    assert run_joint(proj, plan, ctx) == {}
