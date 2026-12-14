"""Execution planning uses only metadata. No method implementations or analysis inputs are needed."""
import copy
import json

import pytest
import yaml

from bioflow import cli, execution, methods, plan, project, provenance, recipes, review
from bioflow.execution_audit import reconcile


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
        card = methods.get("bulk_qc_filter")
        sid = provenance.begin_step(
            project,
            card,
            block["id"],
            {**methods.parameters(card), **block["params"]["qc"]},
        )
        provenance.end_step(project, sid, "done")
        return {"id": block["id"]}

    monkeypatch.setitem(recipes.RECIPES, "bulk_condition", mock_recipe)
    recipes.run_plan(root, doc)
    run = provenance.load_run(root, provenance.list_runs(root)[0]["id"])
    assert run["execution"] == preview["execution"]
    assert run["execution_audit"]["counts"] == {"done": 1, "disabled": 3}
    assert run["execution_audit"]["steps"][0]["call_ids"] == [run["steps"][0]["id"]]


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


def test_sibling_reuse_never_supplies_a_contrast_specific_step():
    steps = [{"step": "qc", "card": "q"}, {"step": "de", "card": "d"}]
    blocks = [{"dataset": ds, "recipe": "bulk_condition", "steps": steps} for ds in ("one", "two")]
    calls = [{"id": "s1", "dataset": "one", "card": "q", "status": "done", "reused_from": {"run": "old"}},
             {"id": "s2", "dataset": "one", "card": "d", "status": "done"}]
    rows = reconcile(blocks, calls, prefix_sources={"two": "one"})["steps"]
    assert [r["status"] for r in rows] == ["reused", "done", "reused", "missing"]
    assert rows[2]["call_ids"] == ["s1"] and rows[2]["reused_from"] == "one"
    assert not rows[3]["call_ids"]


def test_audit_requires_distinct_calls_and_reports_drift():
    steps = [{"step": "first", "card": "a", "card_version": {"code": "abc"}},
             {"step": "second", "card": "a"}, {"step": "custom", "card": "adhoc"}]
    calls = [{"id": "s1", "dataset": "D", "card": "a", "status": "done", "card_version": {"code": "xyz"}},
             {"id": "s2", "dataset": "D", "card": "adhoc:custom", "status": "failed"},
             {"id": "s3", "dataset": "E", "card": "a", "status": "done"}]
    result = reconcile([{"dataset": "D", "recipe": "bulk_condition", "steps": steps}], calls)
    assert result["counts"] == {"changed": 1, "missing": 1, "failed": 1, "extra": 1}


def test_joint_calls_and_nonexecution_are_distinct():
    blocks = [{"dataset": ds, "recipe": "bulk_condition", "steps": [{"step": "qc", "card": "q"}]}
              for ds in ("a", "b", "c", "d")]
    blocks.append({"dataset": "joint", "recipe": "joint",
                   "steps": [{"step": "concordance", "card": "multiomics_concordance"}]})
    calls = [{"id": pair, "dataset": "joint__" + pair, "card": "multiomics_concordance", "status": "done"}
             for pair in ("A__B", "B__C")]
    result = reconcile(blocks, calls, outcomes={"a": "paused", "b": "dropped", "c": "failed"},
                       skips={"d": {"qc": "no input"}})
    assert result["counts"] == {"done": 1, "paused": 1, "dropped": 1, "skipped": 1, "not_run": 1}
    assert result["steps"][-1]["call_ids"] == ["A__B", "B__C"]


def test_review_keeps_other_datasets_after_partial_rerun(tmp_path):
    def save_run(rid, selection, rows):
        directory = tmp_path / provenance.RUNS / rid
        directory.mkdir(parents=True)
        record = {"kind": "plan", "status": "done", "plan_sha256": "current", "only": selection,
                  "execution": [{"dataset": ds} for ds in rows],
                  "execution_audit": {"steps": [{"dataset": ds, "step": "qc", "status": status}
                                                for ds, status in rows.items()]}}
        (directory / "run.json").write_text(json.dumps(record), encoding="utf-8")

    save_run("01", None, {"D": "failed", "E": "missing"})
    save_run("02", ["D"], {"D": "done"})
    issues = review.check_execution(tmp_path)
    assert len(issues) == 1 and issues[0]["level"] == "block" and "E / qc" in issues[0]["msg"]
    save_run("03", ["E"], {"E": "skipped"})
    assert [i["level"] for i in review.check_execution(tmp_path)] == ["warn"]
    save_run("04", None, {"D": "done", "E": "done"})
    assert not review.check_execution(tmp_path)


def test_missing_call_blocks_review_even_with_summary(tmp_path, doc, monkeypatch):
    root = project.init_project("missing", tmp_path)
    monkeypatch.setitem(recipes.RECIPES, "bulk_condition", lambda project, d, ctx: {"id": d["id"]})
    recipes.run_plan(root, doc)
    result = review.review(root, only=["quality"], save=False)
    assert any(i["level"] == "block" and "D / qc" in i["msg"] for i in result["items"])


def test_failure_after_last_call_remains_visible(tmp_path, doc, monkeypatch):
    root = project.init_project("interrupted", tmp_path)

    def interrupt_after_call(project, block, ctx):
        sid = provenance.begin_step(project, methods.get("bulk_qc_filter"), block["id"], {})
        provenance.end_step(project, sid, "done")
        raise ValueError("cannot write summary")

    monkeypatch.setitem(recipes.RECIPES, "bulk_condition", interrupt_after_call)
    with pytest.raises(ValueError, match="cannot write summary"):
        recipes.run_plan(root, doc)
    assert provenance.list_runs(root)[0]["status"] == "failed"
    assert any(i["level"] == "block" for i in review.check_execution(root))


def test_review_checks_the_step_log_after_completion(tmp_path):
    execution = [{"dataset": "D", "recipe": "bulk_condition", "steps": [{"step": "qc", "card": "q"}]}]
    rid = provenance.start_run(tmp_path, kind="plan", extra={"execution": execution})
    directory = tmp_path / provenance.RUNS / rid
    log = directory / "steps.jsonl"
    line = json.dumps({"id": "s001", "dataset": "D", "card": "q", "status": "done"}) + "\n"
    log.write_text(line, encoding="utf-8")
    provenance.finish_run(tmp_path)
    assert not review.check_execution(tmp_path)

    log.write_text(line.replace("done", "failed"), encoding="utf-8")
    assert any(i["level"] == "block" and "steps.jsonl" in i["msg"] for i in review.check_execution(tmp_path))
    log.unlink()
    assert any(i["level"] == "block" and "steps.jsonl" in i["msg"] for i in review.check_execution(tmp_path))

    manifest = directory / "run.json"
    run = json.loads(manifest.read_text(encoding="utf-8"))
    del run["execution_audit"]
    manifest.write_text(json.dumps(run), encoding="utf-8")
    assert any("missing execution_audit" in i["msg"] for i in review.check_execution(tmp_path))
    del run["execution"]
    manifest.write_text(json.dumps(run), encoding="utf-8")
    assert not review.check_execution(tmp_path)  # older manifests have neither field


@pytest.mark.parametrize("error", ["invalid JSON", "duplicate step ID"])
def test_malformed_log_cannot_certify_a_successful_run(tmp_path, error):
    execution = [{"dataset": "D", "recipe": "bulk_condition", "steps": [{"step": "qc", "card": "q"}]}]
    rid = provenance.start_run(tmp_path, kind="plan", extra={"execution": execution})
    line = json.dumps({"id": "s001", "dataset": "D", "card": "q", "status": "done"}) + "\n"
    log = tmp_path / provenance.RUNS / rid / "steps.jsonl"
    log.write_text(line + ("{" if error == "invalid JSON" else line), encoding="utf-8")
    provenance.finish_run(tmp_path)
    assert any(i["level"] == "block" and error in i["msg"] for i in review.check_execution(tmp_path))


def test_subsecond_reruns_sort_by_time_before_random_suffix(monkeypatch):
    from datetime import datetime, timezone
    from unittest.mock import Mock

    clock = Mock()
    clock.now.side_effect = [datetime(2026, 1, 1, microsecond=n, tzinfo=timezone.utc) for n in (1, 2)]
    monkeypatch.setattr(provenance, "datetime", clock)
    monkeypatch.setattr(provenance.secrets, "token_hex", Mock(side_effect=["ffff", "0000"]))
    assert provenance._new_id() < provenance._new_id()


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


@pytest.mark.parametrize("content", [None, "datasets: [", "datasets: [{id: D, params: {deconvolution: broken}}]"])
def test_unreadable_or_invalid_plan_yields_json_error(tmp_path, capsys, content):
    if content is not None:
        plan.plan_path(tmp_path).write_text(content, encoding="utf-8")
    with pytest.raises(SystemExit) as error:
        cli.main(["run", str(tmp_path), "--dry-run", "--json"])
    result = json.loads(capsys.readouterr().out)
    assert error.value.code == 1 and result["problems"]
    assert not result["runnable"] and not result["execution"]
    assert not (tmp_path / "results").exists()


@pytest.mark.parametrize(("patch", "reason"), [
    ({"counts": "local"}, "counts must be a mapping"),
    ({"recipe": "omics_condition", "table": "local"}, "table must be a mapping"),
    ({"params": {"qc": "broken"}}, "params.qc"),
    ({"samples": [{"covariates": []}]}, "covariate mappings"),
    ({"contrast": {"reference": "A", "treated": "A"}}, "must differ"),
])
def test_malformed_inputs_block_both_preview_and_execution(tmp_path, doc, patch, reason):
    doc["datasets"][0].update(patch)
    preview = execution.prepare(doc, tmp_path, force=True)
    assert any(reason in problem for problem in preview.problems)
    with pytest.raises(ValueError, match=reason):
        recipes.run_plan(tmp_path, doc, force=True)
    assert not list(tmp_path.iterdir())


def test_optional_bulk_downstream_steps_resolve_without_warnings(doc):
    doc["datasets"][0]["steps"].extend([
        {"step": "batch_correction", "card": "bulk_batch_correction"},
        {"step": "ml_biomarkers", "card": "bulk_ml_biomarkers"},
        {"step": "survival", "card": "survival_cox_km"},
        {"step": "prognostic_model", "card": "bulk_prognostic_model"},
    ])
    doc["datasets"][0]["params"]["ml_biomarkers"] = {"rf_top": 8}
    prepared = execution.prepare(doc)
    assert not prepared.problems and not prepared.warnings
    step_names = [s["step"] for s in prepared.execution[0]["steps"]]
    assert step_names[:3] == ["qc", "batch_correction", "de"]
    assert step_names[-3:] == ["ml_biomarkers", "survival", "prognostic_model"]
