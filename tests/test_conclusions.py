"""结论卡：每条结论按差异表打证据强弱，接进审稿和报告草稿。"""
import pandas as pd

from bioflow import conclusions as cc, review


def _de(project, ds, rows, name="de_IR_vs_Sham.csv"):
    d = project / "results" / "tables" / ds
    d.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=["gene", "log2FoldChange", "padj"]).to_csv(d / name, index=False)


def test_levels_from_planted_tables(tmp_path):
    _de(tmp_path, "GSE1", [("Cxcl2", 2.1, 1e-6), ("Cyp7a1", -1.5, 1e-4), ("Hmox1", 0.4, 0.3), ("Mt2", 1.2, 0.01)])
    _de(tmp_path, "GSE2", [("Cxcl2", 1.4, 1e-3), ("Cyp7a1", -0.8, 0.2), ("Mt2", -1.0, 0.02)])
    cc.add(tmp_path, "Cxcl2 rises after IR", ["Cxcl2"], "up")
    cc.add(tmp_path, "Cyp7a1 falls", ["Cyp7a1"], "down")
    cc.add(tmp_path, "Hmox1 rises", ["Hmox1"], "up")
    cc.add(tmp_path, "Mt2 rises", ["Mt2"], "up")
    cc.add(tmp_path, "Cyp7a1 rises", ["Cyp7a1"], "up")
    cc.add(tmp_path, "Il6 rises", ["Il6"], "up")
    cc.add(tmp_path, "Cxcl2 only in GSE2", ["Cxcl2"], "up", tables=["GSE2"])
    res = cc.check(tmp_path)
    got = {c["claim"]: c["level"] for c in res["cards"]}
    assert got == {"Cxcl2 rises after IR": "strong", "Cyp7a1 falls": "moderate", "Hmox1 rises": "weak",
                   "Mt2 rises": "mixed", "Cyp7a1 rises": "contradicted", "Il6 rises": "untested",
                   "Cxcl2 only in GSE2": "moderate"}
    card = next(c for c in res["cards"] if c["claim"] == "Cxcl2 rises after IR")
    assert card["support"] == ["GSE1", "GSE2"] and card["against"] == []
    md = (tmp_path / "results/conclusions/conclusions.md").read_text()
    assert "| strong |" in md and "contradicted" in md
    assert [c["id"] for c in cc.load(tmp_path)] == [f"c{i}" for i in range(1, 8)]


def test_review_blocks_contradicted_and_draft_uses_cards(tmp_path):
    _de(tmp_path, "GSE1", [("Cxcl2", -2.0, 1e-6)])
    cc.add(tmp_path, "Cxcl2 rises", ["Cxcl2"], "up")
    res = review.review(tmp_path, only=["conclusions"], save=False)
    items = [i for i in res["items"] if i["section"] == "conclusions"]
    assert items and items[0]["level"] == "block" and res["verdict"] != "ok"
