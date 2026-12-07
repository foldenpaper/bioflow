"""Tests for P0-5: Multimodal conclusion ledger (T1-T4 causal tiers) and causality overclaim warnings."""
from __future__ import annotations

import pandas as pd

from bioflow import conclusions as cc, report


def test_multimodal_conclusions_and_causal_tiers(tmp_path):
    tdir = tmp_path / "results" / "tables" / "GSE1"
    tdir.mkdir(parents=True)
    pd.DataFrame([
        {"gene": "Cxcl2", "log2FoldChange": 2.3, "padj": 1e-5},
    ]).to_csv(tdir / "de_Neutrophil.csv", index=False)
    pd.DataFrame([
        {"cell_type": "Kupffer", "log2FoldChange": -1.4, "padj": 0.004},
    ]).to_csv(tdir / "composition_test.csv", index=False)
    pd.DataFrame([
        {"pathway": "HALLMARK_INFLAMMATORY_RESPONSE", "nes": 2.5, "padj": 0.001},
    ]).to_csv(tdir / "gsea_Hepatocyte.csv", index=False)
    pd.DataFrame([
        {"gene": "Tnf", "r": 0.78, "padj": 0.002},
    ]).to_csv(tdir / "multiomics_concordance.csv", index=False)

    cc.add(tmp_path, "Cxcl2 increases in neutrophils", genes=["Cxcl2"], direction="up")
    cc.add(tmp_path, "Kupffer cells decline after injury", kind="composition",
           features=["Kupffer"], direction="down", design_type="timecourse")
    cc.add(tmp_path, "Inflammatory response rises", kind="pathway",
           features=["HALLMARK_INFLAMMATORY_RESPONSE"], direction="up")
    cc.add(tmp_path, "Tnf mRNA-protein concordant", kind="multiomics",
           features=["Tnf"], direction="up")
    cc.add(tmp_path, "Nlrp3 loss reverses injury", kind="de",
           features=["Cxcl2"], direction="up", evidence_tier="T4")

    res = cc.check(tmp_path)
    by_id = {c["id"]: c for c in res["cards"]}
    assert by_id["c1"]["level"] == "moderate" and by_id["c1"]["causal_tier"] == "T1"
    assert by_id["c2"]["level"] == "moderate" and by_id["c2"]["causal_tier"] == "T3"
    assert by_id["c3"]["level"] == "moderate" and by_id["c3"]["causal_tier"] == "T1"
    assert by_id["c4"]["level"] == "moderate" and by_id["c4"]["causal_tier"] == "T2"
    assert by_id["c5"]["causal_tier"] == "T4"
    md = (tmp_path / "results" / "conclusions" / "conclusions.md").read_text(encoding="utf-8")
    assert "| Tier |" in md and "| T3 |" in md


def test_causality_overclaim_warning(tmp_path):
    # Without conclusions.yaml, report check produces zero overclaim warnings
    rep_dir = tmp_path / "report"
    rep_dir.mkdir(parents=True)
    rep = rep_dir / "report.md"
    rep.write_text("# Report\n\n## Results\nCxcl2 drives liver necrosis.\n", encoding="utf-8")
    assert report.check_causality_overclaim(tmp_path, rep) == []

    tdir = tmp_path / "results" / "tables" / "GSE1"
    tdir.mkdir(parents=True)
    pd.DataFrame([{"gene": "Cxcl2", "log2FoldChange": 2.0, "padj": 1e-4}]).to_csv(tdir / "de_bulk.csv", index=False)
    pd.DataFrame([{"gene": "Nlrp3", "log2FoldChange": 2.5, "padj": 1e-5}]).to_csv(tdir / "de_pert.csv", index=False)

    cc.add(tmp_path, "Cxcl2 rises", genes=["Cxcl2"], direction="up")  # T1 observational
    cc.add(tmp_path, "Nlrp3 knockout proves causal link", genes=["Nlrp3"], direction="up", evidence_tier="T4")

    rep.write_text(
        "# Report\n\n## 4. Results\n"
        "Cxcl2 drives neutrophil recruitment.\n"
        "Cxcl2 may correlate with neutrophil recruitment.\n"
        "Nlrp3 drives pyroptotic injury.\n",
        encoding="utf-8",
    )
    warns = report.check_causality_overclaim(tmp_path, rep)
    assert len(warns) == 1
    assert "overclaiming_causality" in warns[0] and "Cxcl2" in warns[0]
    assert any("overclaiming_causality" in w for w in report.check_all(tmp_path, rep)["warnings"])
