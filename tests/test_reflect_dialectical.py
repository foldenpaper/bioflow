"""Tests for P0-4: Dialectical Pro/Con audit and 8-hidden-variable diagnostics in bioflow.reflect."""
from __future__ import annotations

import pandas as pd
import yaml

from bioflow import decisions, notebook as nb, reflect


def _make_sc_project(tmp_path, steps=None, de_up: int = 10, de_tested: int = 100):
    proj = tmp_path / "proj_diag"
    proj.mkdir(parents=True, exist_ok=True)
    nb.init_notebook(proj)
    steps = steps or [
        {"step": "qc", "card": "qc_mad_filtering", "alternatives": []},
        {"step": "de", "card": "pseudobulk_deseq2", "alternatives": []},
    ]
    plan = {
        "topic": "IRI",
        "organism": "Mus musculus",
        "status": "approved",
        "hypothesis": [],
        "datasets": [{
            "id": "GSE1_scRNA",
            "gse": "GSE1",
            "modality": "scRNA-seq",
            "recipe": "sc_condition",
            "contrast": {"key": "condition", "reference": "Sham", "treated": "IRI"},
            "samples": [
                {"gsm": "G1", "sample": "S1", "condition": "Sham", "batch": "B1", "reader": "h5", "files": []},
                {"gsm": "G2", "sample": "S2", "condition": "Sham", "batch": "B1", "reader": "h5", "files": []},
                {"gsm": "G3", "sample": "S3", "condition": "IRI", "batch": "B1", "reader": "h5", "files": []},
                {"gsm": "G4", "sample": "S4", "condition": "IRI", "batch": "B1", "reader": "h5", "files": []},
            ],
            "features": {"n_samples": 4, "min_reps": 2, "n_batches": 1, "batch_confounded": False},
            "steps": steps,
            "params": {"qc": {"max_pct_mt": "auto"}, "de": {"covariates": []}},
        }],
    }
    (proj / "plan.yaml").write_text(yaml.safe_dump(plan, sort_keys=False), encoding="utf-8")
    summary = {
        "id": "GSE1_scRNA",
        "modality": "scRNA-seq",
        "cell_types": {"Hepatocyte": 800, "Macrophage": 200},
        "mean_fraction": {"Sham": {"Hepatocyte": 0.80, "Macrophage": 0.20}, "IRI": {"Hepatocyte": 0.45, "Macrophage": 0.55}},
        "de": {"Hepatocyte": {"up": de_up, "down": 0, "tested": de_tested}},
    }
    return proj, plan, plan["datasets"][0], summary


def test_clean_run_emits_no_dialectical_audit(tmp_path):
    proj, plan, d, summary = _make_sc_project(tmp_path)
    out = reflect.review_project(proj, run_id="r_clean", write=True)
    assert "dialectical_audits" not in out
    rf = reflect.load_reflection(proj, "r_clean")
    assert "dialectical_audits" not in rf


def test_hypothesis_conflict_triggers_audit_and_flags_measurement_and_dissociation(tmp_path):
    proj, plan, d, summary = _make_sc_project(tmp_path)
    decisions.record(proj, "GSE1_scRNA:hypothesis:0", "ask", "Result contradicts hypothesis",
                     "Expected Macrophage fraction down; found 20% -> 55%.", dataset="GSE1_scRNA", step="report")

    def runner(p, pl, cur_d, ctx):
        return summary

    reflect.run_block_with_reflection(proj, plan, d, {}, runner, "r_conflict")
    rf = reflect.load_reflection(proj, "r_conflict")
    audits = rf.get("dialectical_audits") or {}
    assert "GSE1_scRNA" in audits
    audit = audits["GSE1_scRNA"]
    flagged = set(audit["flagged_hidden_variables"])
    assert {"measurement_process", "observer_sampling_bias", "history_path"} <= flagged
    assert len(audit["hidden_variables"]) == 8
    md = reflect.format_dialectical_md(audit)
    assert "### Pro" in md and "### Con" in md and "Measurement & Ambient Contamination" in md


def test_too_many_de_and_domains_follow_condition_flags(tmp_path):
    proj, plan, d, _ = _make_sc_project(tmp_path)
    d["recipe"] = "spatial_condition"
    tdir = proj / "results" / "tables" / "GSE1_scRNA"
    tdir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({
        "gene": [f"G{i}" for i in range(200)],
        "log2FoldChange": [2.0 if i < 150 else 0.1 for i in range(200)],
        "pvalue": [1e-4 if i < 150 else 0.5 for i in range(200)],
        "padj": [1e-3 if i < 150 else 0.6 for i in range(200)],
        "n_samples_treated": [2] * 200,
        "n_samples_reference": [2] * 200,
    }).to_csv(tdir / "de_Zone1.csv", index=False)
    summ = {"clusters_follow_condition": True, "de_group": "domain", "de_order": ["Zone1"]}
    entries = reflect.review_dataset(proj, d, summary=summ, run_id="r_spatial")
    audit = reflect.dialectical_audit(proj, d, summary=summ, entries=entries)
    assert audit is not None
    flagged = set(audit["flagged_hidden_variables"])
    assert {"measurement_process", "boundary_conditions", "scale_choice"} <= flagged
