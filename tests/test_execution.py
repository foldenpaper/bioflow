"""Execution planning uses only metadata. No method implementations or analysis inputs are needed."""
import copy
import json

import pytest
import yaml

from bioflow import cli, execution, methods, plan, project, provenance, recipes, review


@pytest.fixture
def doc():
    return {"status": "approved", "datasets": [{
        "id": "D", "gse": "local", "modality": "bulk RNA-seq", "recipe": "bulk_condition",
        "samples": [{"sample": f"s{i}", "condition": group} for i, group in enumerate("AABB")],
        "counts": {"source": "local"}, "contrast": {"treated": "B", "reference": "A"},
        "params": {"qc": {"min_count": 7}},
        "steps": [{"step": name, "card": None} for name in ("de", "enrichment", "activity")],
    }]}


@pytest.mark.parametrize("ids", [[], ["typo"], ["D", "typo"]])
def test_invalid_selection_cannot_start_a_run(tmp_path, doc, ids):
    with pytest.raises(ValueError, match="--only"):
        recipes.run_plan(tmp_path, doc, only=ids)
    assert not list(tmp_path.iterdir())


def test_preview_is_read_only_and_matches_actual_run(tmp_path, doc, monkeypatch, capsys):
    root = project.init_project("preview", tmp_path)
    plan.plan_path(root).write_text(yaml.safe_dump(doc), encoding="utf-8")
    before = {p: p.stat().st_mtime_ns for p in root.rglob("*")}
    monkeypatch.setattr(methods, "run", lambda *a, **kw: pytest.fail("ran analysis"))
    monkeypatch.setattr(methods, "load_cards", lambda: pytest.fail("scanned all cards"))
    with pytest.raises(SystemExit) as exit_info:
        cli.main(["run", str(root), "--dry-run", "--json"])
    assert exit_info.value.code == 0
    preview = json.loads(capsys.readouterr().out)
    assert preview["runnable"]
    assert before == {p: p.stat().st_mtime_ns for p in root.rglob("*")}
    qc, de, *_ = preview["execution"][0]["steps"]
    assert qc["source"] == "default" and qc["card"] == "bulk_qc_filter"
    assert qc["params"] == {"min_count": 7} and qc["card_version"]["code"]
    assert de["card"] is None and de["source"] == "plan"

    def mock_recipe(project, block, ctx):
        sid = provenance.begin_step(project, methods.get("bulk_qc_filter"), block["id"], {})
        provenance.end_step(project, sid, "done")
        return {"id": block["id"]}

    monkeypatch.setitem(recipes.RECIPES, "bulk_condition", mock_recipe)
    recipes.run_plan(root, doc)
    run = provenance.load_run(root, provenance.list_runs(root)[0]["id"])
    assert run["execution"] == preview["execution"]


def test_force_only_bypasses_approval(doc):
    doc["status"] = "draft"
    draft = execution.prepare(doc)
    assert draft.problems == [plan.APPROVAL_ERROR] and draft.execution
    assert execution.prepare(doc, force=True).problems == []
    doc["datasets"][0]["id"] = "approved_bad_id"
    doc["datasets"][0]["steps"][0]["card"] = "typo"
    assert "typo" in execution.prepare(doc, force=True).problems[0]


def test_named_contrast_selection_and_dependencies(doc):
    d = doc["datasets"][0]
    sc = {**d, "id": "S", "recipe": "sc_condition", "modality": "scRNA-seq", "steps": []}
    doc["datasets"].append(sc)
    d["contrasts"] = [{**d["contrast"], "name": n} for n in ("one", "two")]
    d["steps"].append({"step": "deconvolution", "card": "bulk_deconvolution_music"})
    d["params"] = {"deconvolution": {"reference": "S"}}
    doc["joint"] = {"steps": []}
    before = copy.deepcopy(doc)
    full = execution.prepare(doc)
    assert not full.problems and not full.warnings
    assert [b["dataset"] for b in full.execution] == ["S", "D__one", "D__two", "joint"]
    subset = execution.prepare(doc, only=["D"])
    assert [b["dataset"] for b in subset.execution] == ["D__one", "D__two"]
    assert len(subset.warnings) == 2
    assert [b["dataset"] for b in execution.prepare(doc, only=["D__two"]).execution] == ["D__two"]
    assert doc == before


def test_integration_decision_and_legacy_domain_alias():
    d = {"recipe": "sc_condition", "params": {"integrate": "harmony"},
         "steps": [{"step": "integration", "card": None}]}
    assert execution.card_for(d, "integration") is None
    assert execution.card_for(d, "integration", "integrate") == "harmony_integration"
    spatial = {"recipe": "spatial_condition", "steps": [{"step": "annotation", "card": "adhoc"}]}
    assert execution.domain_step(spatial) == "annotation"
    assert execution.card_for(spatial, "annotation") == "adhoc"


@pytest.mark.parametrize("flag", ["--dry-run", "--probe"])
def test_preview_cannot_support_a_claim_of_execution(tmp_path, flag):
    items = review.check_claims(tmp_path, "已运行", since=0, commands=[f"python -m bioflow run P {flag}"])
    assert any(i["level"] == "block" for i in items)


def test_joint_rejects_method_substitution(doc):
    doc["joint"] = {"steps": [{"step": "concordance", "card": "bulk_qc_filter"}]}
    assert any("concordance" in issue for issue in execution.prepare(doc).problems)


def test_metadata_only_install_includes_legacy_defaults(monkeypatch):
    monkeypatch.setattr(methods, "load_cards", lambda: pytest.fail("scanned all cards"))
    ds = {"recipe": "sc_condition", "params": {"integrate": "harmony"}}
    spec = methods.plan_install_spec({"datasets": [ds]}, accel="cpu")
    assert any(pkg.startswith("harmonypy") for pkg in spec["packages"])
    ds["steps"] = [{"step": "integration", "card": None}]
    spec = methods.plan_install_spec({"datasets": [ds]}, accel="cpu")
    assert not any(pkg.startswith("harmonypy") for pkg in spec["packages"])
