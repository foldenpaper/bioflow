"""Tests for P0-2: Phase-0 fatal-flaw probe and enriched pre-run falsification predictions."""
from __future__ import annotations

import json
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from bioflow import decisions, probe, recipes


def _dataset(ds_id: str = "GSE1_scRNA", min_reps: int = 2):
    samples = []
    for i in range(min_reps):
        samples.append({"gsm": f"C{i}", "sample": f"Ctrl_{i}", "condition": "Ctrl", "batch": "B1", "files": []})
        samples.append({"gsm": f"T{i}", "sample": f"Trt_{i}", "condition": "Trt", "batch": "B1", "files": []})
    return {
        "id": ds_id,
        "recipe": "sc_condition",
        "modality": "scRNA-seq",
        "contrast": {"key": "condition", "reference": "Ctrl", "treated": "Trt"},
        "samples": samples,
        "features": {"batch_confounded": False},
        "steps": [{"step": "de", "card": "pseudobulk_deseq2"}],
        "params": {"annotation": {"markers": {"Hep": ["Alb"]}}, "de": {}},
    }


def _fake_adata(sample_labels, var_names, X):
    cond_map = {"Ctrl": "Ctrl", "Trt": "Trt"}
    obs = pd.DataFrame({
        "sample": sample_labels,
        "condition": [cond_map.get(s.split("_")[0], "Ctrl") for s in sample_labels],
    })
    return SimpleNamespace(obs=obs, var_names=pd.Index(var_names), X=X, n_obs=len(sample_labels), n_vars=len(var_names))


def test_probe_plan_catches_collapse_markers_and_missing_predictions():
    clean_plan = {
        "status": "approved",
        "hypothesis": [{"cell_type": "Neutrophil", "measure": "fraction", "direction": "up"}],
        "datasets": [_dataset()],
    }
    res = probe.probe_plan(clean_plan)
    assert res["status"] == "pass"

    bad_d = _dataset(min_reps=1)
    bad_d["features"]["batch_confounded"] = True
    bad_d["params"]["annotation"]["markers"] = "TODO: fill markers"
    bad_plan = {"datasets": [bad_d]}
    res_bad = probe.probe_plan(bad_plan)
    assert res_bad["status"] == "block"
    ids = {c["id"] for c in res_bad["checks"]}
    assert {"replicate_collapse", "batch_confounded", "missing_markers", "missing_predictions"} <= ids


def test_probe_adata_healthy_vs_fatal_flaws():
    d = _dataset()
    genes = [f"G{i}" for i in range(100)] + ["Alb", "Cxcl2", "MT-CO1"]
    # Healthy: 30 cells per sample, balanced donors, low MT, low top-20 share, Alb expressed
    sample_labels = (["Ctrl_0"] * 30 + ["Ctrl_1"] * 30 + ["Trt_0"] * 30 + ["Trt_1"] * 30)
    rng = np.random.default_rng(7)
    X = rng.integers(1, 5, size=(120, len(genes))).astype(float)
    X[:, -1] = 0.2  # low MT-CO1
    ad_ok = _fake_adata(sample_labels, genes, X)
    res_ok = probe.probe_adata(ad_ok, d, anchors={"positive": ["Alb"], "negative": ["NonExistentNeg"]})
    assert res_ok["status"] == "pass"

    # Bad: Ctrl_0 dominates (90 vs 5 cells), huge MT-CO1, and positive anchor Alb missing -> block
    bad_labels = ["Ctrl_0"] * 90 + ["Ctrl_1"] * 5 + ["Trt_0"] * 25 + ["Trt_1"] * 25
    X_bad = np.ones((len(bad_labels), len(genes)), dtype=float)
    X_bad[:, genes.index("Alb")] = 0.0
    X_bad[:, genes.index("MT-CO1")] = 200.0
    ad_bad = _fake_adata(bad_labels, genes, X_bad)
    res_bad = probe.probe_adata(ad_bad, d, anchors={"positive": ["Alb"]})
    assert res_bad["status"] == "block"
    bad_ids = {c["id"] for c in res_bad["checks"]}
    assert {"low_cell_sample", "single_donor_dominance", "ambient_or_mt_crisis", "sanity_anchor_missing"} <= bad_ids


def test_probe_bulk_counts():
    d = _dataset("GSE1_bulk")
    counts = pd.DataFrame({
        "Ctrl_0": [100, 10, 0],
        "Ctrl_1": [120, 12, 0],
        "Trt_0": [80, 15, 0],
        "Trt_1": [90, 18, 0],
    }, index=["Alb", "Gapdh", "DeadGene"])
    assert probe.probe_bulk_counts(counts, d, anchors={"positive": ["Alb"]})["status"] == "pass"
    bad = probe.probe_bulk_counts(counts, d, anchors={"positive": ["MissingGene"]})
    assert bad["status"] == "block" and bad["checks"][0]["id"] == "sanity_anchor_missing"


def test_enriched_check_hypotheses_and_predictions(tmp_path):
    d = _dataset("GSE1_scRNA")
    tdir = tmp_path / "results" / "tables" / "GSE1_scRNA"
    tdir.mkdir(parents=True)
    pd.DataFrame([
        {"gene": "Cxcl2", "log2FoldChange": 2.4, "padj": 1e-4},
        {"gene": "WeakGene", "log2FoldChange": 0.2, "padj": 0.01},
    ]).to_csv(tdir / "de_Neutrophil.csv", index=False)
    pd.DataFrame([
        {"cell_type": "Kupffer", "log2FoldChange": -1.8, "padj": 0.002},
    ]).to_csv(tdir / "composition_test.csv", index=False)
    pd.DataFrame([
        {"pathway": "HALLMARK_FERROPTOSIS", "nes": 2.1, "padj": 0.005},
    ]).to_csv(tdir / "gsea_Hepatocyte.csv", index=False)

    plan_doc = {
        "hypothesis": [
            {"gene": "Cxcl2", "cell_type": "Neutrophil", "measure": "expression", "direction": "up"},
        ],
        "predictions": [
            {"cell_type": "Kupffer", "measure": "composition", "direction": "down"},
            {"pathway": "HALLMARK_FERROPTOSIS", "measure": "pathway", "direction": "down",
             "falsify_if": "If ferroptosis falls instead of rising, necrotic burst mechanism fails."},
            {"gene": "WeakGene", "cell_type": "Neutrophil", "measure": "expression", "direction": "up", "min_abs_lfc": 1.0},
        ],
    }
    summary = {"mean_fraction": {"Ctrl": {}, "Trt": {}}}
    with pytest.raises(decisions.DecisionPending):
        recipes.check_hypotheses(tmp_path, plan_doc, d, summary)

    decs = {x["key"]: x for x in decisions.load(tmp_path)}
    assert decs["GSE1_scRNA:hypothesis:0"]["level"] == "auto"
    assert decs["GSE1_scRNA:prediction:0"]["level"] == "auto"
    assert decs["GSE1_scRNA:prediction:1"]["level"] == "ask"
    assert "necrotic burst mechanism fails" in decs["GSE1_scRNA:prediction:1"]["detail"]

    pred_file = tmp_path / "results" / "summary" / "GSE1_scRNA_predictions.json"
    assert pred_file.exists()
    records = json.loads(pred_file.read_text(encoding="utf-8"))["records"]
    statuses = [r["status"] for r in records]
    assert statuses == ["supported", "supported", "falsified", "inconclusive"]
