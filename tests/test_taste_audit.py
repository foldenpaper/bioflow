"""Tests for P0-3: Bayesian journal taste scoring, collinearity, double-counting, and blind audit."""
from __future__ import annotations

import subprocess
import sys

import pytest

from bioflow import taste


def _calibration_records():
    # Planted separation: positives score high (4-5) across orthogonal dimensions, negatives score low (1-3)
    recs = []
    for i in range(12):
        recs.append({
            "label": 1,
            "scores": {
                "problem_significance": 5 if i % 2 == 0 else 4,
                "mechanistic_rigor": 4 if i % 3 == 0 else 5,
                "generality_robustness": 4,
                "narrative_visual_impact": 5 if i < 6 else 4,
            },
        })
        recs.append({
            "label": 0,
            "scores": {
                "problem_significance": 2 if i % 2 == 0 else 1,
                "mechanistic_rigor": 2,
                "generality_robustness": 3 if i % 3 == 0 else 2,
                "narrative_visual_impact": 2 if i < 6 else 1,
            },
        })
    return recs


def test_fit_lr_and_calibration_auc():
    recs = _calibration_records()
    lr = taste.fit_lr_table(recs)
    assert lr["problem_significance"][5] > lr["problem_significance"][1]
    ev = taste.evaluate_calibration(recs, lr, prior=0.10)
    assert ev["roc_auc"] is not None and ev["roc_auc"] > 0.85
    assert ev["mean_pos"] > ev["mean_neg"]


def test_bayesian_score_monotonicity_and_validation():
    low = taste.bayesian_score({"problem_significance": 1, "mechanistic_rigor": 2,
                                "generality_robustness": 2, "narrative_visual_impact": 2})
    high = taste.bayesian_score({"problem_significance": 5, "mechanistic_rigor": 4,
                                 "generality_robustness": 4, "narrative_visual_impact": 5})
    assert not high["calibrated"] and high["posterior_prob"] is None and high["posterior_odds"] is None
    assert "uncalibrated" in high["note"]
    assert high["log_lr_sum"] > low["log_lr_sum"]
    assert low["weakest_dim"] == "problem_significance"

    fitted = {d: {1: 0.2, 2: 0.5, 3: 1.0, 4: 2.0, 5: 5.0} for d in taste.ORTHOGONAL_DIMS}
    cal = taste.bayesian_score({"problem_significance": 5}, prior=0.10, lr_table=fitted)
    assert cal["calibrated"] and cal["posterior_odds"] == pytest.approx(5.0 / 9.0, rel=1e-5)
    with pytest.raises(ValueError):
        taste.bayesian_score({"unknown_dim": 3}, lr_table=fitted)

    with pytest.raises(ValueError):
        taste.bayesian_score({"problem_significance": 6})
    with pytest.raises(ValueError):
        taste.bayesian_score({"problem_significance": 3}, prior=1.2)


def test_collinearity_and_evidence_double_counting():
    recs = [
        {"scores": {"dim_a": 1, "dim_b": 1, "dim_c": 5}},
        {"scores": {"dim_a": 2, "dim_b": 2, "dim_c": 3}},
        {"scores": {"dim_a": 4, "dim_b": 4, "dim_c": 2}},
        {"scores": {"dim_a": 5, "dim_b": 5, "dim_c": 4}},
    ]
    col = taste.check_collinearity(recs, dims=("dim_a", "dim_b", "dim_c"), threshold=0.70)
    assert any({c["dim_a"], c["dim_b"]} == {"dim_a", "dim_b"} for c in col)

    ev = [
        {"dataset": "GSE1", "kind": "de"},
        {"dataset": "GSE1", "kind": "gsea"},
        {"dataset": "GSE1", "kind": "ppi"},
        {"dataset": "GSE2", "kind": "de"},
    ]
    warns = taste.detect_evidence_double_counting(ev)
    assert len(warns) == 1 and "GSE1" in warns[0]


def test_blind_abstract_audit_strips_hype_and_saves(tmp_path):
    (tmp_path / "report").mkdir()
    (tmp_path / "report" / "report.md").write_text(
        "# Study\n\nThis groundbreaking landscape reveals for the first time unprecedented novel insights "
        "(n = 120 samples). However, it remained unclear how macrophage inhibition reverses the switch.\n",
        encoding="utf-8",
    )
    audit = taste.blind_abstract_audit(
        tmp_path,
        scores={"problem_significance": 4, "mechanistic_rigor": 4,
                "generality_robustness": 3, "narrative_visual_impact": 4},
        save=True,
    )
    assert len(audit["hype_hits"]) >= 4
    assert "groundbreaking" not in audit["blind_text"].lower()
    assert audit["coverage_signals"]["gap"] and audit["coverage_signals"]["mechanism"]
    assert "limitations" in audit["missing_signals"]
    assert audit["bayesian"]["calibrated"] is False and audit["bayesian"]["posterior_prob"] is None
    assert "UNCALIBRATED" in (tmp_path / "results" / "review" / "taste_audit.md").read_text(encoding="utf-8")
    assert (tmp_path / "results" / "review" / "taste_audit.json").is_file()
    assert (tmp_path / "results" / "review" / "taste_audit.md").is_file()


def test_cli_paper_taste_help():
    out = subprocess.run(
        [sys.executable, "-m", "bioflow", "paper", "taste", "--help"],
        capture_output=True, text=True, check=True,
    ).stdout
    assert "--score" in out and "--save" in out
