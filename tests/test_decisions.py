"""Decision log, method rules and their use in plan checks (no network, no scanpy)."""
import pytest
import yaml

from bioflow import decisions as dc, plan, rules


def test_levels_and_resume(tmp_path):
    dc.auto(tmp_path, "a", "mt cap 50%", dataset="D")
    dc.notify(tmp_path, "n", "Sample S lost 35%", dataset="D",
              options=[{"id": "keep", "label": "Keep"}, {"id": "exclude", "label": "Drop"}], recommended="keep")
    opts = [{"id": "x", "label": "X"}, {"id": "y", "label": "Y"}]
    with pytest.raises(dc.DecisionPending):
        dc.ask(tmp_path, "q", "Batch = condition", opts, "x", dataset="D")
    assert [d["key"] for d in dc.pending(tmp_path)] == ["q"]
    assert dc.find(tmp_path, "n")["chosen"] == "keep"
    assert "needs your choice" in dc.summary_text(tmp_path) and "you can change it" in dc.summary_text(tmp_path)
    with pytest.raises(ValueError):
        dc.resolve(tmp_path, "q", "z")
    dc.resolve(tmp_path, "q", "y")
    assert dc.ask(tmp_path, "q", "Batch = condition", opts, "x") == "y"  # a re-run does not ask again
    assert not dc.pending(tmp_path)
    dc.mark_seen(tmp_path)
    assert not dc.unseen_notices(tmp_path)
    table = dc.report_section(tmp_path)
    assert "user decision" in table and "| D |" in table


def test_rules_pick_methods():
    rows = lambda groups, batches: [{"condition": g, "batch": b} for g, b in zip(groups, batches)]  # noqa: E731
    f = rules.features(rows("AAABBB", "111111"), "scRNA-seq")
    s = {x["step"]: x for x in rules.choose(f, "sc_condition")}
    assert s["integration"]["card"] is None and s["de"]["card"] == "pseudobulk_deseq2"
    f = rules.features(rows("AABB", "1212"), "scRNA-seq")
    s = {x["step"]: x for x in rules.choose(f, "sc_condition")}
    assert s["integration"]["card"] == "harmony_integration"
    assert s["de"]["card"] is None and s["de"]["alternatives"][0]["card"] == "pseudobulk_deseq2"  # 2 vs 2
    f = rules.features(rows("AABB", "1122"), "scRNA-seq")
    assert f["batch_confounded"]
    s = {x["step"]: x for x in rules.choose(f, "sc_condition")}
    assert s["integration"]["card"] is None and "condition" in s["integration"]["why"]
    f = {**rules.features(rows("AAABBB", "121212"), "scRNA-seq"), "gpu": True, "est_cells": 80_000}
    assert {x["step"]: x for x in rules.choose(f, "sc_condition")}["integration"]["card"] == "scvi_integration"


def test_confounded_plan_waits_and_method_switch(tmp_path):
    p = {"status": "approved", "datasets": [{
        "id": "D", "recipe": "sc_condition", "modality": "scRNA-seq",
        "contrast": {"key": "condition", "reference": "A", "treated": "B"},
        "samples": [{"sample": f"s{i}", "condition": c, "batch": b} for i, (c, b) in enumerate(zip("AABB", "1122"))],
        "features": {"batch_confounded": True}, "params": {"annotation": {"markers": {"CellA": ["Gene1", "Gene2"]}}, "de": {}},
        "steps": rules.choose(rules.features([{"condition": c, "batch": b} for c, b in zip("AABB", "1122")],
                                             "scRNA-seq"), "sc_condition")}]}
    (tmp_path / "plan.yaml").write_text(yaml.safe_dump(p), encoding="utf-8")
    plan._plan_decisions(tmp_path, p["datasets"][0])
    assert any("waiting for your decision" in b for b in plan.check(plan.load(tmp_path), tmp_path))
    dc.resolve(tmp_path, "D:batch_confounded", "proceed")
    assert plan.check(plan.load(tmp_path), tmp_path) == []
    plan.set_step_card(tmp_path, "D", "de", "pseudobulk_deseq2")
    st = {x["step"]: x for x in plan.load(tmp_path)["datasets"][0]["steps"]}
    assert st["de"]["card"] == "pseudobulk_deseq2" and st["de"]["alternatives"][-1]["card"] is None
    assert dc.find(tmp_path, "D:method:de")["by"] == "user"
    with pytest.raises(ValueError):
        plan.set_step_card(tmp_path, "D", "de", "made_up_card")


def test_resolving_one_dataset_preserves_other_pending_decisions(tmp_path):
    opts = [{"id": "stop", "label": "Pause"}]
    for ds in ["A", "B"]:
        with pytest.raises(dc.DecisionPending):
            dc.ask(tmp_path, ds, "Check sample", opts, "stop", dataset=ds)
    dc.resolve(tmp_path, "A", "stop")
    assert [q["dataset"] for q in dc.pending(tmp_path)] == ["B"]
