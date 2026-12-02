from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
import yaml

from bioflow import draft, report, synthesis
from bioflow.project import init_project


def test_meta_uses_inverse_variance_and_weighted_stouffer_underflow():
    pytest.importorskip("statsmodels")
    d = pd.DataFrame({"log2FoldChange": [1.0, 1.2], "lfcSE": [0.2, 0.2], "pvalue": [0.001, 0.001]})
    result = synthesis.pool(d)
    assert result["log2FoldChange"] == pytest.approx(1.1) and result["I2"] == 0
    assert result["ci_low"] < 1.1 < result["ci_high"]

    # Opposite effects cancel to z == 0 with direction_concordance == 0.0
    d_opp = pd.DataFrame({"log2FoldChange": [1.0, -1.0], "pvalue": [0.001, 0.001]})
    r = synthesis.pool(d_opp)
    assert r["z"] == pytest.approx(0.0) and r["pvalue"] == pytest.approx(1.0) and r["direction_concordance"] == 0.0

    # Underflow p = 0.0 in one tiny cohort stays finite and sample-size weighted
    d_under = pd.DataFrame(
        {
            "log2FoldChange": [2.0, -0.1, -0.1, -0.1],
            "pvalue": [0.0, 0.8, 0.8, 0.8],
            "n_samples_treated": [2, 20, 20, 20],
            "n_samples_reference": [2, 20, 20, 20],
        }
    )
    ru = synthesis.pool(d_under)
    assert np.isfinite(ru["z"]) and abs(ru["z"]) < 4.0


def test_meta_matches_design_species_and_passes_report_check(tmp_path):
    pytest.importorskip("statsmodels")
    proj = init_project("syn", tmp_path)
    blocks = []
    genes = [f"Gene{i:02d}" for i in range(25)]
    for name, org, shift in (("CohortA", "Mus musculus (Mouse)", 0.0), ("CohortB", "mouse", 0.2)):
        folder = proj / "results/tables" / name
        folder.mkdir(parents=True)
        pd.DataFrame(
            {
                "gene": genes,
                "log2FoldChange": [1.5 + shift] * 22 + [-1.2] * 3,
                "lfcSE": [0.15] * 25,
                "padj": [1e-6] * 25,
                "n_samples_treated": [4] * 25,
                "n_samples_reference": [4] * 25,
            }
        ).to_csv(folder / "de_Kupffer.csv", index=False)
        (proj / "results/summary").mkdir(parents=True, exist_ok=True)
        (proj / "results/summary" / f"{name}.json").write_text(
            '{"id":"' + name + '","modality":"scRNA-seq","n_cells":400,"replicates":{"T":4,"C":4},'
            '"cell_types":{"Kupffer":400},"contrast":{"treated":"T","reference":"C"},'
            '"de_order":["Kupffer"],"de":{"Kupffer":{"up":22,"down":3,"tested":25}}}',
            encoding="utf-8",
        )
        blocks.append(
            dict(
                id=name,
                gse="local",
                recipe="sc_condition",
                organism=org,
                modality="scRNA-seq",
                contrast={"treated": "T", "reference": "C"},
                samples=[{"sample": f"{name}_{g}{i}", "condition": g} for g in ("T", "C") for i in range(4)],
                steps=[],
                params={},
            )
        )
    (proj / "plan.yaml").write_text(yaml.safe_dump({"status": "approved", "datasets": blocks}), encoding="utf-8")
    r = pd.read_csv(synthesis.synthesize(proj))
    assert len(r) == 25 and r["n_datasets"].eq(2).all() and r["direction_concordance"].eq(1.0).all()

    rep = draft.draft_report(proj)
    assert "## Cross-cohort synthesis" in rep.read_text(encoding="utf-8")
    checks = report.check_all(proj, rep)
    assert checks["numbers"] == [], checks
