"""Stage 2 (A1-A4 & B1-B4) regression tests for parameter resolution, runtime provenance, secret redaction, and audit."""
from __future__ import annotations

from copy import deepcopy
import json
import subprocess
import sys
from types import ModuleType

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import yaml

from bioflow import (
    cli,
    decisions,
    execution,
    execution_audit,
    gate,
    io,
    methods,
    plan,
    plots,
    project,
    provenance,
    quality,
    recipes,
    recipes_bulk,
    review,
    shared,
)
from bioflow.execution_audit import reconcile


@pytest.fixture(autouse=True)
def _close_open_runs():
    yield
    for key in list(provenance._ACTIVE):
        provenance.finish_run(provenance._ACTIVE[key]["project"])
    provenance._READS.clear()


def _bulk_plan() -> dict:
    return {
        "topic": "param-audit",
        "seed": 11,
        "status": "approved",
        "datasets": [
            {
                "id": "D",
                "gse": "local",
                "organism": "Mus musculus",
                "modality": "bulk RNA-seq",
                "recipe": "bulk_condition",
                "samples": [{"sample": f"s{i}", "condition": grp, "batch": f"b{i % 2}"} for i, grp in enumerate("AAABBB")],
                "counts": {"source": "local"},
                "contrast": {"treated": "B", "reference": "A", "key": "condition"},
                "params": {
                    "qc": {"min_count": 7, "parts": {"pca": True, "biotypes": False}},
                },
                "steps": [
                    {"step": "de", "card": None},
                    {"step": "enrichment", "card": None},
                    {"step": "activity", "card": None},
                ],
            }
        ],
    }


def test_a1_equivalent_values_with_different_dict_order_and_containers_pass(tmp_path):
    root = project.init_project("a1_order", tmp_path)
    decisions.record(
        root,
        "S:batch_confounded",
        "ask",
        "Batch and condition coincide",
        options=[{"id": "proceed", "label": "Proceed"}, {"id": "integrate", "label": "Integrate"}],
        recommended="proceed",
    )
    decisions.resolve(root, "S:batch_confounded", "integrate")

    sc_plan = {
        "seed": 17,
        "status": "approved",
        "datasets": [
            {
                "id": "S",
                "gse": "local",
                "organism": "Mus musculus",
                "modality": "scRNA-seq",
                "recipe": "sc_condition",
                "samples": [
                    {"sample": f"s{i}", "gsm": f"GSM{i}", "condition": grp, "batch": grp, "reader": "10x_mtx", "files": ["x"]}
                    for i, grp in enumerate("AABB")
                ],
                "contrast": {"treated": "B", "reference": "A"},
                "params": {
                    "qc": {"nmads": 4, "mt_prefixes": ["MT-", "mt-"]},
                    "doublets": False,
                    "annotation": {
                        "markers": {"T_cell": ["Cd3d", "Cd3e"], "B_cell": ["Cd79a", "Ms4a1"]},
                        "resolution": 0.6,
                    },
                },
                "steps": [
                    {"step": "integration", "card": None},
                    {"step": "de", "card": None},
                ],
            }
        ],
    }
    prepared = execution.prepare(sc_plan, root)
    assert not prepared.problems
    steps_by_name = {s["step"]: s for s in prepared.execution[0]["steps"]}

    # Distinguish default, explicit plan override, and resolved decision sources.
    qc_step = steps_by_name["qc"]
    assert qc_step["param_sources"]["nmads"] == "plan"
    assert qc_step["param_sources"]["sample_key"] == "default"
    assert qc_step["expected_params"]["nmads"] == 4

    ann_step = steps_by_name["annotation"]
    assert steps_by_name["integration"]["source"] == "decision"
    assert ann_step["param_sources"]["use_rep"] == "decision"
    assert ann_step["expected_params"]["use_rep"] == "X_pca_harmony"
    assert ann_step["param_sources"]["markers"] == "plan"
    assert ann_step["param_sources"]["seed"] == "plan"
    assert ann_step["expected_params"]["seed"] == 17

    # Simulate step log with reversed nested dict key ordering and tuple-vs-list equivalence.
    calls = []
    for idx, name in enumerate(("qc", "normalize", "integration", "annotation"), start=1):
        st = steps_by_name[name]
        params = dict(reversed(list(st["expected_params"].items())))
        if name == "qc":
            params["mt_prefixes"] = ("MT-", "mt-")
        if name == "annotation":
            params["markers"] = {"B_cell": ["Cd79a", "Ms4a1"], "T_cell": ["Cd3d", "Cd3e"]}
        calls.append(
            {
                "id": f"s{idx:03d}",
                "dataset": "S",
                "card": st["card"],
                "card_version": st["card_version"],
                "params": params,
                "status": "done",
            }
        )

    audit = reconcile(prepared.execution, calls)
    assert audit["counts"] == {"done": 4, "disabled": 1}
    assert all("param_mismatches" not in row for row in audit["steps"])

    # Sequence element order and bool-vs-int distinctions must still be caught.
    bad_calls = [dict(c, params=dict(c["params"])) for c in calls]
    bad_calls[2]["params"]["scale"] = 1 if isinstance(bad_calls[2]["params"].get("scale"), bool) else bad_calls[2]["params"].get("scale")
    bad_calls[-1]["params"]["markers"] = {"B_cell": ["Ms4a1", "Cd79a"], "T_cell": ["Cd3d", "Cd3e"]}
    bad_audit = reconcile(prepared.execution, bad_calls)
    ann_row = next(r for r in bad_audit["steps"] if r["step"] == "annotation")
    assert ann_row["status"] == "param_mismatch"
    assert ann_row["param_mismatches"][0]["field"] == "markers"

    from bioflow.execution_audit import params_equal
    assert not params_equal(True, 1)
    assert not params_equal(False, 0)
    assert not params_equal("7", 7)


def test_a2_silent_rewrite_of_explicit_parameter_blocks_review_and_names_target(tmp_path, monkeypatch, capsys):
    root = project.init_project("a2_rewrite", tmp_path)
    doc = _bulk_plan()
    plan.plan_path(root).write_text(yaml.safe_dump(doc), encoding="utf-8")

    def silent_rewrite_recipe(proj, block, ctx):
        card = methods.get("bulk_qc_filter")
        # Silently rewrite explicit min_count=7 back to card default 10 and flip nested parts.biotypes.
        rewritten = {
            **methods.parameters(card),
            "min_count": 10,
            "parts": {"biotypes": True, "pca": True},
        }
        sid = provenance.begin_step(proj, card, block["id"], rewritten)
        provenance.end_step(proj, sid, "done")
        return {"id": block["id"]}

    monkeypatch.setitem(recipes.RECIPES, "bulk_condition", silent_rewrite_recipe)
    recipes.run_plan(root, doc)

    run = provenance.load_run(root, provenance.list_runs(root)[0]["id"])
    qc_row = run["execution_audit"]["steps"][0]
    assert qc_row["status"] == "param_mismatch"
    mismatch_fields = {m["field"] for m in qc_row["param_mismatches"]}
    assert mismatch_fields == {"min_count", "parts"}

    # CLI `review <project> --step run` must exit non-zero and name dataset, step, and fields.
    with pytest.raises(SystemExit) as exc_text:
        cli.main(["review", str(root), "--step", "run", "--no-save"])
    assert exc_text.value.code == 1
    out_text = capsys.readouterr().out
    assert "D" in out_text and "qc" in out_text
    assert "min_count" in out_text and "parts" in out_text

    with pytest.raises(SystemExit) as exc_json:
        cli.main(["review", str(root), "--step", "run", "--json", "--no-save"])
    assert exc_json.value.code == 1
    payload = json.loads(capsys.readouterr().out)
    assert payload["verdict"] == "block"
    exec_msgs = [i["msg"] for i in payload["items"] if i["section"] == "quality" and i["level"] == "block"]
    assert any("D" in m and "qc" in m and "min_count" in m for m in exec_msgs)


def test_a2_recipes_preserve_explicit_overrides_across_cards(tmp_path, monkeypatch):
    root = project.init_project("a2_recipe_forwarding", tmp_path)
    doc = _bulk_plan()
    sc_block = {
        "id": "S",
        "gse": "local",
        "organism": "Mus musculus",
        "modality": "scRNA-seq",
        "recipe": "sc_condition",
        "samples": [
            {"sample": f"c{i}", "gsm": f"GSM{i}", "condition": grp, "reader": "10x_mtx", "files": ["x"]}
            for i, grp in enumerate("AABB")
        ],
        "contrast": {"treated": "B", "reference": "A"},
        "params": {"normalize": {"seed": 99}, "doublets": False, "annotation": {"markers": {"T": ["Cd3d"]}}},
        "steps": [{"step": "de", "card": None}],
    }
    doc["datasets"].insert(0, sc_block)
    bulk_ds = doc["datasets"][1]
    bulk_ds["steps"] = [
        {"step": "de", "card": "bulk_edger_qlf"},
        {"step": "enrichment", "card": None},
        {"step": "activity", "card": None},
        {"step": "deconvolution", "card": "bulk_deconvolution_music"},
    ]
    bulk_ds["params"]["de"] = {"covariates": ["batch"], "alpha": 0.01}
    bulk_ds["params"]["deconvolution"] = {"reference": "S", "min_ref_subjects": 3}

    prepared = execution.prepare(doc, root)
    assert not prepared.problems
    sc_steps = {s["step"]: s for s in prepared.execution[0]["steps"]}
    assert sc_steps["normalize"]["expected_params"]["seed"] == 99

    bulk_steps = {s["step"]: s for s in prepared.execution[1]["steps"]}
    assert bulk_steps["de"]["expected_params"]["covariates"] == ["batch"]
    assert bulk_steps["de"]["expected_params"]["alpha"] == 0.01
    assert "reference" not in bulk_steps["deconvolution"]["expected_params"]
    assert bulk_steps["deconvolution"]["param_sources"]["reference"] == "runtime"
    assert bulk_steps["deconvolution"]["expected_params"]["min_ref_subjects"] == 3

    # Verify recipes_bulk forwards covariates to bulk_edger_qlf and min_ref_subjects to deconvolution.
    captured = {}

    def fake_load_bulk(proj, d, data_dir, quick=False, seed=0):
        obs = pd.DataFrame(
            {"sample": [s["sample"] for s in d["samples"]], "condition": [s["condition"] for s in d["samples"]], "batch": [s["batch"] for s in d["samples"]]},
            index=[s["sample"] for s in d["samples"]],
        )
        a = ad.AnnData(np.ones((len(obs), 4), dtype=float), obs=obs, var=pd.DataFrame(index=["G1", "G2", "G3", "G4"]))
        a.uns["dataset"] = d["id"]
        return a

    def fake_methods_run(card_id, adata, proj=None, dataset=None, **kw):
        captured[card_id] = kw
        if card_id == "bulk_edger_qlf":
            adata.uns["bulk_de"] = pd.DataFrame({"gene": ["G1"], "log2FoldChange": [2.0], "pvalue": [0.001], "padj": [0.01]})
        elif card_id == "bulk_deconvolution_music":
            tdir = proj / "results" / "tables" / dataset
            tdir.mkdir(parents=True, exist_ok=True)
            pd.DataFrame({"sample": ["s0", "s3"], "condition": ["A", "B"], "cell_type": ["T", "T"], "fraction": [0.5, 0.6]}).to_csv(
                tdir / "deconvolution.csv", index=False
            )
            adata.uns["deconvolution"] = {"n_genes": 4}
        return adata

    monkeypatch.setattr(recipes_bulk, "load_bulk", fake_load_bulk)
    monkeypatch.setattr(recipes_bulk.methods, "run", fake_methods_run)
    monkeypatch.setattr(recipes_bulk, "run_step_card", lambda proj, d, step, cid, a, ds, **kw: fake_methods_run(cid, a, proj, dataset=ds, **kw))
    monkeypatch.setattr(recipes_bulk.gate, "guard", lambda proj, d, summary, fig_fn: summary)

    ref_adata = ad.AnnData(np.ones((4, 4), dtype=float))
    ref_adata.uns["dataset"] = "S"
    ctx = {"data_dir": tmp_path / "data", "seed": 11, "adata": {"S": ref_adata}}
    recipes_bulk.bulk_condition(root, bulk_ds, ctx)

    assert captured["bulk_edger_qlf"]["covariates"] == ["batch"]
    assert captured["bulk_deconvolution_music"]["min_ref_subjects"] == 3
    assert captured["bulk_deconvolution_music"]["reference"] is ref_adata


def test_a3_dynamic_runtime_values_record_value_and_source_and_mark_unverifiable(tmp_path, monkeypatch):
    root = project.init_project("a3_dynamic", tmp_path)
    doc = _bulk_plan()
    sc_block = {
        "id": "S",
        "gse": "local",
        "organism": "Mus musculus",
        "modality": "scRNA-seq",
        "recipe": "sc_condition",
        "samples": [
            {"sample": f"c{i}", "gsm": f"GSM{i}", "condition": grp, "reader": "10x_mtx", "files": ["x"]}
            for i, grp in enumerate("AABB")
        ],
        "contrast": {"treated": "B", "reference": "A"},
        "params": {"doublets": False, "annotation": {"markers": {"T": ["Cd3d"]}}},
        "steps": [{"step": "de", "card": None}],
    }
    doc["datasets"].insert(0, sc_block)
    doc["datasets"][1]["steps"] = [
        {"step": "de", "card": None},
        {"step": "enrichment", "card": None},
        {"step": "activity", "card": None},
        {"step": "deconvolution", "card": "bulk_deconvolution_music"},
    ]
    doc["datasets"][1]["params"]["deconvolution"] = {"reference": "S", "min_ref_subjects": 2}

    ref_adata = ad.AnnData(np.ones((6, 5), dtype=float))
    ref_adata.uns["dataset"] = "S"

    def mock_sc(proj, block, ctx):
        for step_name, card_id in (("qc", "qc_mad_filtering"), ("normalize", "normalize_hvg_pca"), ("annotation", "leiden_marker_annotation")):
            card = methods.get(card_id)
            step_spec = next(s for s in execution.prepare(doc, proj).execution[0]["steps"] if s["step"] == step_name)
            sid = provenance.begin_step(proj, card, block["id"], dict(step_spec["expected_params"]))
            if step_name == "qc":
                provenance.note_runtime_param("max_pct_mt", 23.4, source="data:median_plus_3mad", project=proj)
                methods.default_n_cpus(None, n_features=500)
            provenance.end_step(proj, sid, "done")
        ctx.setdefault("adata", {})[block["id"]] = ref_adata
        return {"id": block["id"]}

    def mock_bulk(proj, block, ctx):
        qc_card = methods.get("bulk_qc_filter")
        qc_spec = next(s for s in execution.prepare(doc, proj).execution[1]["steps"] if s["step"] == "qc")
        sid1 = provenance.begin_step(proj, qc_card, block["id"], dict(qc_spec["expected_params"]))
        provenance.end_step(proj, sid1, "done")

        dec_card = methods.get("bulk_deconvolution_music")
        dec_spec = next(s for s in execution.prepare(doc, proj).execution[1]["steps"] if s["step"] == "deconvolution")
        sid2 = provenance.begin_step(
            proj,
            dec_card,
            block["id"],
            {**dec_spec["expected_params"], "reference": ctx["adata"]["S"]},
        )
        provenance.end_step(proj, sid2, "done")
        return {"id": block["id"]}

    monkeypatch.setitem(recipes.RECIPES, "sc_condition", mock_sc)
    monkeypatch.setitem(recipes.RECIPES, "bulk_condition", mock_bulk)
    recipes.run_plan(root, doc)

    run = provenance.load_run(root, provenance.list_runs(root)[0]["id"])
    sc_qc_row = next(r for r in run["execution_audit"]["steps"] if r["dataset"] == "S" and r["step"] == "qc")
    assert sc_qc_row["status"] == "done"
    assert sc_qc_row["runtime_params"]["max_pct_mt"] == {"value": 23.4, "source": "data:median_plus_3mad"}
    assert sc_qc_row["runtime_params"]["n_cpus"]["value"] >= 1
    assert sc_qc_row["runtime_params"]["n_cpus"]["source"]
    assert sc_qc_row["unverifiable_params"]["max_pct_mt"]["status"] == "unverifiable"

    dec_row = next(r for r in run["execution_audit"]["steps"] if r["dataset"] == "D" and r["step"] == "deconvolution")
    assert dec_row["status"] == "done"
    assert dec_row["runtime_params"]["reference"]["value"]["dataset"] == "S"
    assert dec_row["runtime_params"]["reference"]["value"]["shape"] == [6, 5]
    assert dec_row["runtime_params"]["reference"]["source"] == "upstream_dataset:S"
    assert dec_row["unverifiable_params"]["reference"]["status"] == "unverifiable"
    assert not review.check_execution(root)

    # Passing a wrong upstream dataset AnnData when plan specified reference='S' must fail audit!
    wrong_ref = ad.AnnData(np.ones((6, 5), dtype=float))
    wrong_ref.uns["dataset"] = "WRONG_SC"
    ref_adata = wrong_ref
    recipes.run_plan(root, doc)
    bad_run = provenance.load_run(root, provenance.list_runs(root)[0]["id"])
    bad_dec = next(r for r in bad_run["execution_audit"]["steps"] if r["dataset"] == "D" and r["step"] == "deconvolution")
    assert bad_dec["status"] == "param_mismatch"
    assert bad_dec["param_mismatches"][0]["field"] == "reference"
    assert any(i["level"] == "block" and "deconvolution" in i["msg"] and "reference" in i["msg"] for i in review.check_execution(root))


def test_a3_missing_runtime_provenance_marks_unverifiable_and_warns_in_review(tmp_path):
    root = project.init_project("a3_missing_rt", tmp_path)
    doc = _bulk_plan()
    sc_block = {
        "id": "S",
        "gse": "local",
        "organism": "Mus musculus",
        "modality": "scRNA-seq",
        "recipe": "sc_condition",
        "samples": [
            {"sample": f"c{i}", "gsm": f"GSM{i}", "condition": grp, "reader": "10x_mtx", "files": ["x"]}
            for i, grp in enumerate("AABB")
        ],
        "contrast": {"treated": "B", "reference": "A"},
        "params": {"doublets": False, "annotation": {"markers": {"T": ["Cd3d"]}}},
        "steps": [{"step": "de", "card": None}],
    }
    doc["datasets"].insert(0, sc_block)
    doc["datasets"][1]["steps"] = [
        {"step": "de", "card": None},
        {"step": "enrichment", "card": None},
        {"step": "activity", "card": None},
        {"step": "deconvolution", "card": "bulk_deconvolution_music"},
    ]
    doc["datasets"][1]["params"]["deconvolution"] = {"reference": "S", "min_ref_subjects": 2}
    prepared = execution.prepare(doc, root, only=["D"])
    rid = provenance.start_run(
        root,
        kind="plan",
        plan=doc,
        extra={"execution": prepared.execution, "only": ["D"], "dataset_outcomes": {"D": "done"}},
    )
    qc_spec, *_ = [s for s in prepared.execution[0]["steps"] if s["step"] == "qc"]
    dec_spec, *_ = [s for s in prepared.execution[0]["steps"] if s["step"] == "deconvolution"]
    step_lines = [
        {
            "id": "s001",
            "dataset": "D",
            "card": "bulk_qc_filter",
            "card_version": qc_spec["card_version"],
            "params": qc_spec["expected_params"],
            "status": "done",
        },
        {
            "id": "s002",
            "dataset": "D",
            "card": "bulk_deconvolution_music",
            "card_version": dec_spec["card_version"],
            # Dynamic `reference` missing both value and runtime_params provenance.
            "params": dec_spec["expected_params"],
            "status": "done",
        },
    ]
    (root / provenance.RUNS / rid / "steps.jsonl").write_text(
        "".join(json.dumps(x) + "\n" for x in step_lines),
        encoding="utf-8",
    )
    provenance.finish_run(root, "done")
    run = provenance.load_run(root, rid)
    dec_row = next(r for r in run["execution_audit"]["steps"] if r["step"] == "deconvolution")
    assert dec_row["status"] == "done"
    assert dec_row["unverifiable_params"]["reference"]["reason"] == "missing_runtime_provenance"
    warns = review.check_execution(root)
    assert any(i["level"] == "warn" and "D" in i["msg"] and "deconvolution" in i["msg"] and "reference" in i["msg"] for i in warns)


def test_a4_dry_run_side_effect_free_historical_readable_and_secrets_redacted(tmp_path, monkeypatch, capsys):
    # 1. Preview writes zero files and executes zero external computations or card imports.
    root = project.init_project("a4_preview_and_secrets", tmp_path)
    cache_dir = tmp_path / "cache"
    monkeypatch.setenv("BIOFLOW_CACHE", str(cache_dir))

    secret_bduss = "BDUSS_SUPER_SECRET_VALUE_9911"
    secret_cookie = "COOKIE_SUPER_SECRET_VALUE_8822"
    secret_stoken = "STOKEN_SUPER_SECRET_VALUE_7733"
    secret_apikey = "sk-bioflow-live-secret-6644"
    secret_cli_tok = "cli-token-secret-5500"
    secret_url_pw = "urlPassSecret4411"
    secret_bearer = "Bearer eyJhbGciOiJIUzI1NiIsInR5cCI6IkpXVCJ9.secretpayload"

    monkeypatch.setenv("BIOFLOW_BAIDU_BDUSS", secret_bduss)
    monkeypatch.setenv("BIOFLOW_BAIDU_COOKIES", secret_cookie)
    monkeypatch.setenv("BIOFLOW_BAIDU_STOKEN", secret_stoken)
    monkeypatch.setenv("BIOFLOW_API_KEY", secret_apikey)

    doc = _bulk_plan()
    doc["datasets"][0]["params"]["qc"]["api_key"] = secret_apikey
    doc["datasets"][0]["params"]["qc"]["auth_header"] = secret_bearer
    plan.plan_path(root).write_text(yaml.safe_dump(doc), encoding="utf-8")

    # Override card with a run.py that explodes if imported during dry-run preview.
    fake_card_dir = tmp_path / "fake_qc_card"
    fake_card_dir.mkdir()
    orig_card = methods.get("bulk_qc_filter")
    (fake_card_dir / "card.yaml").write_text((orig_card["_dir"] / "card.yaml").read_text(encoding="utf-8"), encoding="utf-8")
    (fake_card_dir / "run.py").write_text(
        'DEFAULTS = {"min_count": 10, "min_samples": 2, "parts": None}\n'
        'raise RuntimeError("card code imported during read-only preview")\n',
        encoding="utf-8",
    )

    before_root = {p: (p.stat().st_size, p.stat().st_mtime_ns) for p in root.rglob("*")}
    with methods.override("bulk_qc_filter", fake_card_dir), monkeypatch.context() as m:
        m.setattr(subprocess, "run", lambda *a, **kw: pytest.fail("spawned external subprocess during preview"))
        with pytest.raises(SystemExit) as exit_info:
            cli.main(["run", str(root), "--dry-run", "--json"])
    assert exit_info.value.code == 0
    preview_raw = capsys.readouterr().out
    assert before_root == {p: (p.stat().st_size, p.stat().st_mtime_ns) for p in root.rglob("*")}
    assert not cache_dir.exists()
    for secret in (secret_bduss, secret_cookie, secret_stoken, secret_apikey, "eyJhbGciOiJIUzI1NiIsInR5cCI6IkpXVCJ9"):
        assert secret not in preview_raw

    # 2. Run provenance logs must redact secrets across run.json, plan.yaml, steps.jsonl, inputs.jsonl
    # while keeping normal *_key bioinformatics parameter names intact.
    raw_input = tmp_path / "counts.tsv"
    raw_input.write_text("gene\ts0\nG1\t10\n", encoding="utf-8")
    rid = provenance.start_run(
        root,
        seed=11,
        kind="plan",
        plan=doc,
        argv=["bioflow", "notebook", "--token", secret_cli_tok, f"--bduss={secret_bduss}"],
    )
    provenance.note_input(
        raw_input,
        url=f"https://alice:{secret_url_pw}@example.org/counts.tsv?token={secret_cli_tok}&cohort=1",
        project=root,
        dataset_id="D",
    )
    sid = provenance.begin_step(
        root,
        orig_card,
        "D",
        {
            "min_count": 7,
            "condition_key": "condition",
            "sample_key": "sample",
            "batch_key": "batch",
            "api_key": secret_apikey,
            "authorization": secret_bearer,
        },
    )
    provenance.note_runtime_param("service_token", secret_cli_tok, source="env:TOKEN", project=root)
    provenance.end_step(root, sid, "done")
    provenance.finish_run(root, "done")

    run_dir = root / provenance.RUNS / rid
    for f in run_dir.rglob("*"):
        if f.is_file():
            content = f.read_text(encoding="utf-8")
            for secret in (
                secret_bduss,
                secret_cookie,
                secret_stoken,
                secret_apikey,
                secret_cli_tok,
                secret_url_pw,
                "eyJhbGciOiJIUzI1NiIsInR5cCI6IkpXVCJ9",
            ):
                assert secret not in content, f"leaked secret in {f.name}"

    loaded = provenance.load_run(root, rid)
    step_params = loaded["steps"][0]["params"]
    assert step_params["condition_key"] == "condition"
    assert step_params["sample_key"] == "sample"
    assert step_params["batch_key"] == "batch"
    assert step_params["api_key"] == "[REDACTED]"

    # 3. Historical run records (pre-execution legacy and PR #66 schema without expected_params) stay readable.
    hist_root = project.init_project("a4_history", tmp_path)
    legacy_dir = hist_root / provenance.RUNS / "20260101T000000Z-000001aaaa"
    legacy_dir.mkdir(parents=True)
    (legacy_dir / "run.json").write_text(
        json.dumps({"id": legacy_dir.name, "kind": "plan", "status": "done", "started": "2026-01-01T00:00:00Z", "seed": 0}),
        encoding="utf-8",
    )
    (legacy_dir / "steps.jsonl").write_text(
        json.dumps({"id": "s001", "dataset": "D", "card": "bulk_qc_filter", "params": {"min_count": 10}, "status": "done"}) + "\n",
        encoding="utf-8",
    )
    assert provenance.load_run(hist_root, legacy_dir.name)["steps"][0]["params"] == {"min_count": 10}
    assert review.review(hist_root, save=False)["verdict"] == "pass"

    pr66_dir = hist_root / provenance.RUNS / "20260601T000000Z-000002bbbb"
    pr66_dir.mkdir(parents=True)
    pr66_step = json.dumps({"id": "s001", "dataset": "D", "card": "bulk_qc_filter", "status": "done"}) + "\n"
    (pr66_dir / "steps.jsonl").write_text(pr66_step, encoding="utf-8")
    _, steps_sha = execution_audit_sha(pr66_dir / "steps.jsonl")
    (pr66_dir / "run.json").write_text(
        json.dumps(
            {
                "id": pr66_dir.name,
                "kind": "plan",
                "status": "done",
                "plan_sha256": "pr66sha",
                "execution": [{"dataset": "D", "recipe": "bulk_condition", "steps": [{"step": "qc", "card": "bulk_qc_filter"}]}],
                "execution_audit": {
                    "counts": {"done": 1},
                    "steps": [{"dataset": "D", "step": "qc", "card": "bulk_qc_filter", "status": "done", "call_ids": ["s001"]}],
                    "failed_datasets": [],
                    "steps_sha256": steps_sha,
                },
            }
        ),
        encoding="utf-8",
    )
    assert review.review(hist_root, save=False)["verdict"] == "pass"


def execution_audit_sha(path):
    from bioflow.execution_audit import read_step_log
    return read_step_log(path, parse=False)


def _spatial_block(params: dict | None = None, *, steps: list[dict] | None = None) -> dict:
    return {
        "id": "S",
        "gse": "local",
        "organism": "Mus musculus",
        "modality": "spatial",
        "recipe": "spatial_condition",
        "contrast": {"key": "condition", "reference": "A", "treated": "B"},
        "samples": [
            {"sample": f"s{i}", "gsm": f"GSM{i}", "condition": c, "group": g, "batch": f"b{i % 2}", "files": ["x"]}
            for i, (c, g) in enumerate(zip("AABBAABB", "XXYYXYYX"))
        ],
        "params": params if params is not None else {"annotation": {"markers": {"group1": ["a"]}, "resolution": 0.3}},
        "steps": steps if steps is not None else [{"step": s, "card": None} for s in ("qc", "normalize", "stats", "de")],
    }


def _spatial_adata(block: dict) -> ad.AnnData:
    obs = pd.DataFrame(block["samples"])[["sample", "condition", "group", "batch"]].copy()
    obs.index = [f"spot_{i}" for i in range(len(obs))]
    adata = ad.AnnData(
        np.ones((len(obs), 4), dtype=float),
        obs=obs,
        var=pd.DataFrame(index=["G1", "G2", "G3", "G4"]),
    )
    adata.obsm["spatial"] = np.column_stack([np.arange(len(obs), dtype=float), np.zeros(len(obs), dtype=float)])
    adata.uns["dataset"] = block["id"]
    return adata


def _two_contrast_bulk_plan(
    *,
    second_key: str = "group",
    batch_card: str | None = "bulk_batch_correction",
    batch_params: dict | None = None,
) -> dict:
    params: dict = {}
    if batch_params is not None:
        params["batch_correction"] = dict(batch_params)
    return {
        "seed": 11,
        "status": "approved",
        "datasets": [
            {
                "id": "D",
                "gse": "local",
                "organism": "Mus musculus",
                "modality": "bulk RNA-seq",
                "recipe": "bulk_condition",
                "counts": {"source": "local"},
                "samples": [
                    {"sample": f"s{i}", "condition": c, "group": g, "batch": f"b{i % 2}"}
                    for i, (c, g) in enumerate(zip("AAABBB", "XXYYXY"))
                ],
                "contrasts": [
                    {"name": "first", "key": "condition", "reference": "A", "treated": "B"},
                    {"name": "second", "key": second_key, "reference": "X", "treated": "Y"},
                ],
                "params": params,
                "steps": [{"step": "batch_correction", "card": batch_card}]
                + [{"step": s, "card": None} for s in ("qc", "de", "enrichment", "activity")],
            }
        ],
    }


def test_b1_spatial_alias_resolution_consistency_and_conflicts(tmp_path, monkeypatch):
    root = project.init_project("b1_alias", tmp_path)

    # Negative 1: conflicting params.annotation vs params.domains must fail in planning & preview naming both fields.
    conflict_doc = {
        "status": "approved",
        "datasets": [
            _spatial_block(
                {
                    "annotation": {"markers": {"group1": ["a"]}, "resolution": 0.3},
                    "domains": {"markers": {"group1": ["a"]}, "resolution": 0.9},
                }
            )
        ],
    }
    _, checked_probs = plan.checked_blocks(conflict_doc, root)
    prep_probs = execution.prepare(conflict_doc, root).problems
    for probs in (checked_probs, prep_probs):
        assert any("params.annotation" in p and "params.domains" in p and "resolution" in p for p in probs), probs

    # Negative 2: non-dict annotation or domains rejected cleanly without AttributeError.
    for bad_field in ("annotation", "domains"):
        bad_doc = {"status": "approved", "datasets": [_spatial_block({bad_field: ["not_a_dict"]})]}
        _, probs = plan.checked_blocks(bad_doc, root)
        assert any(f"params.{bad_field}" in p for p in probs), probs
        prep = execution.prepare(bad_doc, root)
        assert any(f"params.{bad_field}" in p for p in prep.problems), prep.problems

    # Positive: annotation-only, domains-only, and matching values produce identical preview and executed resolution.
    variants = [
        {"annotation": {"markers": {"group1": ["a"]}, "resolution": 0.3}},
        {"domains": {"markers": {"group1": ["a"]}, "resolution": 0.3}},
        {
            "annotation": {"markers": {"group1": ["a"]}, "resolution": 0.3},
            "domains": {"markers": {"group1": ["a"]}, "resolution": 0.3},
        },
    ]
    previews = []
    executed_resolutions = []
    monkeypatch.setitem(sys.modules, "scanpy", ModuleType("scanpy"))
    monkeypatch.setattr(recipes, "qc_decisions", lambda *a: None)
    monkeypatch.setattr(recipes.gate, "guard", lambda p, b, summary, fig: summary)

    for idx, p_cfg in enumerate(variants):
        sub = project.init_project(f"b1_alias_{idx}", tmp_path)
        block = _spatial_block(deepcopy(p_cfg))
        prepared = execution.prepare({"status": "approved", "datasets": [block]}, sub)
        assert not prepared.problems, prepared.problems
        dom_step = next(s for s in prepared.execution[0]["steps"] if s["step"] == "domains")
        previews.append(dom_step["expected_params"])
        assert dom_step["expected_params"]["resolution"] == 0.3

        seen = {}
        monkeypatch.setattr(recipes, "load_dataset", lambda *a, _b=block, **kw: _spatial_adata(_b))

        def record_step(proj, blk, step, card, obj, dataset, **kw):
            seen[step] = kw
            obj.obs[kw["key"]] = ["d1", "d2"] * 4
            return obj

        monkeypatch.setattr(recipes, "run_step_card", record_step)
        recipes.spatial_condition(sub, prepared.blocks[0], {"share": False, "data_dir": tmp_path})
        executed_resolutions.append(seen["domains"]["resolution"])

    assert previews[0] == previews[1] == previews[2]
    assert executed_resolutions == [0.3, 0.3, 0.3]


def test_b1_spatial_cache_and_checkpoint_invalidation_matrix(tmp_path):
    root = project.init_project("b1_cache_matrix", tmp_path)
    marker_file = tmp_path / "markers.json"
    marker_file.write_text(json.dumps({"group1": ["G1", "G2"]}), encoding="utf-8")

    def _make_block(params: dict) -> dict:
        return _spatial_block(
            params,
            steps=[
                {"step": "qc", "card": None},
                {"step": "normalize", "card": "normalize_hvg_pca"},
                {"step": "domains", "card": "leiden_marker_annotation"},
                {"step": "de", "card": None},
            ],
        )

    def _sig_state(block: dict, ctx: dict | None = None):
        c = dict(ctx or {"data_dir": root, "checkpoint": True, "resume": False})
        _, shared_sig, settings = recipes._shared_start(root, block, c)
        stages = recipes._checkpoint_runner(root, block, c).signatures
        return shared_sig, settings, stages["normalized"], stages["annotated"]

    base = _make_block({"annotation": {"markers": str(marker_file), "resolution": 0.3}})
    base_shared, base_settings, base_norm, base_ann = _sig_state(base)

    # Store real shared snapshot and checkpoint for base so restore() hits can be tested directly.
    adata = _spatial_adata(base)
    assert shared.store(root, base["id"], "annotated", base_shared, adata, base_settings) is not None
    cp_write = recipes._checkpoint_runner(root, base, {"data_dir": root, "checkpoint": True, "resume": False})
    cp_write.run("normalized", lambda: adata)
    cp_write.run("annotated", lambda: adata)

    # Case 4.1: identical inputs -> reuse / reuse / reuse.
    same = _make_block({"annotation": {"markers": str(marker_file), "resolution": 0.3}})
    same_shared, _, same_norm, same_ann = _sig_state(same)
    assert (same_norm, same_ann, same_shared) == (base_norm, base_ann, base_shared)
    restored_shared, _, _ = recipes._shared_start(root, same, {"data_dir": root})
    assert restored_shared is not None
    cp_same = recipes._checkpoint_runner(root, same, {"data_dir": root, "checkpoint": False, "resume": True})
    assert {"normalized", "annotated"} <= cp_same.skip

    # Case 4.2: annotation.resolution 0.3 -> 0.9 -> retain normalized / invalidate annotated & _shared_start.
    res_changed = _make_block({"annotation": {"markers": str(marker_file), "resolution": 0.9}})
    res_shared, _, res_norm, res_ann = _sig_state(res_changed)
    assert res_norm == base_norm
    assert res_ann != base_ann and res_shared != base_shared
    assert recipes._shared_start(root, res_changed, {"data_dir": root})[0] is None
    cp_res = recipes._checkpoint_runner(root, res_changed, {"data_dir": root, "checkpoint": False, "resume": True})
    assert "normalized" in cp_res.skip and "annotated" not in cp_res.skip

    # Case 4.3: same marker file path, changed content -> retain normalized / invalidate annotated & _shared_start.
    marker_file.write_text(json.dumps({"group1": ["G3", "G4"]}), encoding="utf-8")
    file_shared, _, file_norm, file_ann = _sig_state(same)
    assert file_norm == base_norm
    assert file_ann != base_ann and file_shared != base_shared
    assert recipes._shared_start(root, same, {"data_dir": root})[0] is None
    cp_file = recipes._checkpoint_runner(root, same, {"data_dir": root, "checkpoint": False, "resume": True})
    assert "normalized" in cp_file.skip and "annotated" not in cp_file.skip

    # Restore original file content and test Case 4.4: equivalent domains alias -> retain / equivalent reuse / equivalent reuse.
    marker_file.write_text(json.dumps({"group1": ["G1", "G2"]}), encoding="utf-8")
    alias = _make_block({"domains": {"markers": str(marker_file), "resolution": 0.3}})
    alias_shared, _, alias_norm, alias_ann = _sig_state(alias)
    assert (alias_norm, alias_ann, alias_shared) == (base_norm, base_ann, base_shared)
    assert recipes._shared_start(root, alias, {"data_dir": root})[0] is not None
    cp_alias = recipes._checkpoint_runner(root, alias, {"data_dir": root, "checkpoint": False, "resume": True})
    assert {"normalized", "annotated"} <= cp_alias.skip

    # Case 4.5: conflicting alias values -> terminated at planning stage.
    conflict = _make_block(
        {
            "annotation": {"markers": str(marker_file), "resolution": 0.3},
            "domains": {"markers": str(marker_file), "resolution": 0.9},
        }
    )
    conflict_plan = {"status": "approved", "datasets": [conflict]}
    assert execution.prepare(conflict_plan, root).problems
    with pytest.raises(ValueError, match="conflicting"):
        recipes.run_plan(root, conflict_plan)

    # Case 4.6: stale schema: 2 (or omitted schema) snapshot & checkpoint invalidated, then recovers & reuses schema: 3.
    for legacy_settings in ({"schema": 2}, {}):
        _, shared_meta_p, _ = shared._paths(root, base["id"], "annotated", base_shared)
        shared_meta = json.loads(shared_meta_p.read_text(encoding="utf-8"))
        shared_meta["settings"] = legacy_settings
        shared_meta_p.write_text(json.dumps(shared_meta), encoding="utf-8")
        assert recipes._shared_start(root, base, {"data_dir": root})[0] is None

        cp_base_dir = shared._dir(root, base["id"])
        _, cp_meta_p, _ = shared._paths(root, base["id"], "checkpoints/annotated", base_ann, base_dir=cp_base_dir)
        cp_meta = json.loads(cp_meta_p.read_text(encoding="utf-8"))
        cp_meta["settings"] = {"stage": "annotated", **legacy_settings}
        cp_meta_p.write_text(json.dumps(cp_meta), encoding="utf-8")
        cp_legacy = recipes._checkpoint_runner(root, base, {"data_dir": root, "checkpoint": False, "resume": True})
        assert "annotated" not in cp_legacy.skip

    # Re-write with schema: 3 (overwrite stale checkpoint by removing stale annotated file) and confirm clean reuse.
    _, cp_meta_p, _ = shared._paths(root, base["id"], "checkpoints/annotated", base_ann, base_dir=shared._dir(root, base["id"]))
    cp_meta_p.unlink()
    assert shared.store(root, base["id"], "annotated", base_shared, adata, base_settings) is not None
    cp_reexec = recipes._checkpoint_runner(root, base, {"data_dir": root, "checkpoint": True, "resume": False})
    cp_reexec.run("annotated", lambda: adata)
    saved_shared = json.loads(shared._paths(root, base["id"], "annotated", base_shared)[1].read_text(encoding="utf-8"))
    saved_cp = json.loads(cp_meta_p.read_text(encoding="utf-8"))
    assert saved_shared["settings"]["schema"] == 3 and saved_cp["settings"]["schema"] == 3
    assert recipes._shared_start(root, base, {"data_dir": root})[0] is not None
    assert "annotated" in recipes._checkpoint_runner(root, base, {"data_dir": root, "checkpoint": False, "resume": True}).skip


@pytest.mark.parametrize("bad_key", ["", "   ", 123, "sample", "condition", "zone", "library_id", "cohort"])
def test_b1_spatial_invalid_output_key_rejected_in_planning(tmp_path, bad_key):
    root = project.init_project("b1_bad_key", tmp_path)
    block = _spatial_block({"domains": {"markers": {"g1": ["G1"]}, "key": bad_key}})
    block["contrast"]["key"] = "cohort"
    for s in block["samples"]:
        s["cohort"] = s["condition"]
    doc = {"status": "approved", "datasets": [block]}
    assert plan.checked_blocks(doc, root)[1]
    assert execution.prepare(doc, root).problems
    with pytest.raises(ValueError, match="plan not runnable"):
        recipes.run_plan(root, doc)


def test_b1_spatial_custom_output_column_propagation_and_preserved_semantics(tmp_path, monkeypatch):
    def _run_spatial_case(name: str, params: dict, *, with_gradient: bool = False):
        sub = project.init_project(name, tmp_path)
        steps = [
            {"step": "qc", "card": None},
            {"step": "normalize", "card": None},
            {"step": "domains", "card": "leiden_marker_annotation"},
            {"step": "stats", "card": "squidpy_spatial_stats"},
            {"step": "de", "card": "pseudobulk_deseq2"},
        ]
        block = _spatial_block(params, steps=steps)
        prepared = execution.prepare({"status": "approved", "datasets": [block]}, sub)
        assert not prepared.problems, prepared.problems

        recorded_calls: dict[str, dict] = {}
        plot_calls: dict[str, list] = {"spatial": [], "composition": [], "volcano": [], "sample_expression": []}

        fake_scanpy = ModuleType("scanpy")
        fake_tl = ModuleType("tl")

        def fake_score_genes(adata, genes, score_name="score", random_state=0):
            adata.obs[score_name] = np.linspace(0.0, 1.0, adata.n_obs)

        def _make_adata():
            a = _spatial_adata(block)
            if with_gradient:
                # 3 spots per sample so per-sample tertile qcut has distinct ranks.
                rep = ad.concat([a] * 3, join="outer", index_unique="-")
                rep.obsm["spatial"] = np.column_stack([np.arange(rep.n_obs, dtype=float), np.zeros(rep.n_obs, dtype=float)])
                rep.uns["dataset"] = block["id"]
                return rep
            return a

        fake_tl.score_genes = fake_score_genes
        fake_scanpy.tl = fake_tl
        monkeypatch.setitem(sys.modules, "scanpy", fake_scanpy)
        monkeypatch.setattr(recipes, "load_dataset", lambda *a, **kw: _make_adata())
        monkeypatch.setattr(recipes, "qc_decisions", lambda *a: None)

        def fake_step_card(proj, blk, step, card, obj, dataset, **kw):
            recorded_calls[step] = kw
            if step == "domains":
                col = kw["key"]
                obj.obs[col] = (["r1", "r2"] * ((obj.n_obs + 1) // 2))[: obj.n_obs]
                obj.uns["spatial_clusters"] = col
            return obj

        def fake_methods_run(card_id, obj, proj=None, dataset=None, **kw):
            recorded_calls["de"] = kw
            grp = kw["group_key"]
            assert grp in obj.obs.columns, f"missing group_key {grp!r} in obs"
            obj.uns["pseudobulk_de"] = {
                "r1": pd.DataFrame({"gene": ["G1"], "log2FoldChange": [2.0], "pvalue": [0.001], "padj": [0.01]})
            }
            return obj

        class _DummyAx:
            def set_axis_off(self):
                pass

        monkeypatch.setattr(recipes, "run_step_card", fake_step_card)
        monkeypatch.setattr(recipes.methods, "run", fake_methods_run)
        monkeypatch.setattr(recipes, "layout", lambda spec, **kw: ("FIG", {ch: _DummyAx() for ch in set(spec.replace(";", ""))}))
        monkeypatch.setattr(recipes, "save_figure", lambda fig, out: None)
        monkeypatch.setattr(
            plots,
            "spatial",
            lambda proj, data, **kw: plot_calls["spatial"].append({"data": data, **kw}),
        )
        monkeypatch.setattr(
            plots,
            "composition",
            lambda proj, data, **kw: plot_calls["composition"].append({"data": data, **kw}),
        )
        monkeypatch.setattr(plots, "volcano", lambda proj, data, **kw: plot_calls["volcano"].append({"data": data, **kw}))
        monkeypatch.setattr(
            plots,
            "sample_expression",
            lambda proj, data, **kw: plot_calls["sample_expression"].append({"data": data, **kw}),
        )

        # Let gate.guard call spatial_figure directly while bypassing CSV table checks.
        monkeypatch.setattr(recipes.gate, "check", lambda p, b, s: [])
        monkeypatch.setattr(recipes.gate, "apply", lambda p, b, issues: "pass")
        monkeypatch.setattr(recipes.gate, "write", lambda p, ds, issues, s=None: None)

        summary = recipes.spatial_condition(sub, prepared.blocks[0], {"share": False, "data_dir": tmp_path})
        return prepared, summary, recorded_calls, plot_calls

    # 1. Custom domains.key = "region": propagates to domains, stats, de, summary, and spatial_figure.
    prep_r, sum_r, calls_r, plots_r = _run_spatial_case(
        "b1_region",
        {"domains": {"markers": {"r1": ["G1"], "r2": ["G2"]}, "key": "region"}},
    )
    steps_r = {s["step"]: s for s in prep_r.execution[0]["steps"]}
    assert steps_r["stats"]["expected_params"]["cluster_key"] == "region"
    assert steps_r["de"]["expected_params"]["group_key"] == "region"
    assert calls_r["domains"]["key"] == "region"
    assert calls_r["stats"]["cluster_key"] == "region"
    assert calls_r["de"]["group_key"] == "region"
    assert sum_r["domains"] == {"r1": 4, "r2": 4}
    assert sum_r["domain_key"] == "region" and sum_r["de_group"] == "region"
    assert all(c["color"] == "region" for c in plots_r["spatial"])
    assert plots_r["composition"][0]["color"] == "region"

    # 2. Default "domain" preserved when key omitted.
    _, sum_d, calls_d, plots_d = _run_spatial_case(
        "b1_default_dom",
        {"domains": {"markers": {"r1": ["G1"], "r2": ["G2"]}}},
    )
    assert calls_d["domains"]["key"] == "domain"
    assert calls_d["stats"]["cluster_key"] == "domain"
    assert calls_d["de"]["group_key"] == "domain"
    assert sum_d["domains"] == {"r1": 4, "r2": 4}
    assert all(c["color"] == "domain" for c in plots_d["spatial"])

    # 3. Explicit stats.cluster_key + de.group_key overrides preserved through spatial_figure without KeyError.
    prep_o, sum_o, calls_o, plots_o = _run_spatial_case(
        "b1_override_keys",
        {
            "domains": {"markers": {"r1": ["G1"], "r2": ["G2"]}, "key": "region"},
            "stats": {"cluster_key": "group"},
            "de": {"group_key": "batch"},
        },
    )
    steps_o = {s["step"]: s for s in prep_o.execution[0]["steps"]}
    assert steps_o["stats"]["expected_params"]["cluster_key"] == "group"
    assert steps_o["de"]["expected_params"]["group_key"] == "batch"
    assert calls_o["stats"]["cluster_key"] == "group"
    assert calls_o["de"]["group_key"] == "batch"
    assert sum_o["stats_cluster_key"] == "group" and sum_o["de_group"] == "batch"
    assert all(c["color"] == "group" for c in plots_o["spatial"])
    assert plots_o["composition"][0]["color"] == "group"

    # 4. Gradient-partition "zone" semantics preserved.
    _, sum_g, calls_g, plots_g = _run_spatial_case(
        "b1_gradient_zone",
        {
            "domains": {"markers": {"H": ["G1"], "L": ["G2"]}, "key": "region"},
            "gradient": {"high": "H", "low": "L", "name": "zonation"},
        },
        with_gradient=True,
    )
    assert calls_g["de"]["group_key"] == "zone"
    assert sum_g["de_group"] == "zone"
    assert any(c["data"].endswith("spatial_zones") and c["color"] == "zone" and c["palette_key"] == "domain" for c in plots_g["spatial"])
    assert not gate.check_modality(_spatial_block(), {**sum_g, "clusters_follow_condition": True})
    assert any(
        i["id"] == "domains_follow_condition"
        for i in gate.check_modality(_spatial_block(), {**sum_r, "clusters_follow_condition": True})
    )


def test_b2_contrast_prefix_batch_correction_condition_key_reuse(tmp_path, monkeypatch):
    def _bulk_adata(block: dict) -> ad.AnnData:
        obs = pd.DataFrame(block["samples"])[["sample", "condition", "group", "batch"]].copy()
        obs.index = obs["sample"].tolist()
        a = ad.AnnData(np.ones((len(obs), 3), dtype=float), obs=obs)
        a.uns["dataset"] = block["id"]
        return a

    monkeypatch.setattr(recipes_bulk, "load_bulk", lambda p, b, *a: _bulk_adata(b))
    monkeypatch.setattr(recipes_bulk.gate, "guard", lambda p, b, summary, fig: summary)

    # 1. Negative: condition vs group -> invokes batch_correction once each.
    root1 = project.init_project("b2_bc_diff", tmp_path)
    doc1 = _two_contrast_bulk_plan(second_key="group", batch_card="bulk_batch_correction")
    prep1 = execution.prepare(doc1, root1)
    used1 = []
    monkeypatch.setattr(recipes_bulk, "run_step_card", lambda p, b, s, c, obj, ds, **kw: (used1.append((s, kw.get("condition_key"))), obj)[1])
    ctx1 = {"data_dir": tmp_path}
    for blk in prep1.blocks:
        recipes_bulk.bulk_condition(root1, blk, ctx1)
    assert used1 == [("batch_correction", "condition"), ("batch_correction", "group")]
    assert not ctx1.get("prefix_sources")

    # 2. Negative: explicit condition_key overrides (cond_a vs cond_b) -> separate invocations.
    root2 = project.init_project("b2_bc_override_diff", tmp_path)
    b_a = {**_two_contrast_bulk_plan(batch_params={"condition_key": "cond_a"})["datasets"][0], "id": "D__a", "source_dataset": "D"}
    b_b = {**_two_contrast_bulk_plan(batch_params={"condition_key": "cond_b"})["datasets"][0], "id": "D__b", "source_dataset": "D"}
    b_a["contrast"] = {"name": "a", "key": "condition", "reference": "A", "treated": "B"}
    b_b["contrast"] = {"name": "b", "key": "condition", "reference": "A", "treated": "B"}
    used2 = []
    monkeypatch.setattr(recipes_bulk, "run_step_card", lambda p, b, s, c, obj, ds, **kw: (used2.append((ds, kw.get("condition_key"))), obj)[1])
    ctx2 = {"data_dir": tmp_path}
    for blk in (b_a, b_b):
        recipes_bulk.bulk_condition(root2, blk, ctx2)
    assert used2 == [("D__a", "cond_a"), ("D__b", "cond_b")]

    # 3. Positive: identical effective condition_key (via explicit override matching across condition vs group) reuses once.
    root3 = project.init_project("b2_bc_same_override", tmp_path)
    doc3 = _two_contrast_bulk_plan(second_key="group", batch_card="bulk_batch_correction", batch_params={"condition_key": "condition"})
    prep3 = execution.prepare(doc3, root3)
    used3 = []
    monkeypatch.setattr(recipes_bulk, "run_step_card", lambda p, b, s, c, obj, ds, **kw: (used3.append((ds, kw.get("condition_key"))), obj)[1])
    ctx3 = {"data_dir": tmp_path}
    for blk in prep3.blocks:
        recipes_bulk.bulk_condition(root3, blk, ctx3)
    assert used3 == [("D__first", "condition")]
    assert ctx3.get("prefix_sources") == {"D__second": "D__first"}

    # 4. Positive: disabled batch_correction (card=None) still reuses qc across different contrast.key values.
    root4 = project.init_project("b2_bc_disabled", tmp_path)
    doc4 = _two_contrast_bulk_plan(second_key="group", batch_card=None)
    doc4["datasets"][0]["steps"][1]["card"] = "bulk_qc_filter"
    prep4 = execution.prepare(doc4, root4)
    used4 = []
    monkeypatch.setattr(recipes_bulk, "run_step_card", lambda p, b, s, c, obj, ds, **kw: (used4.append((ds, s)), obj)[1])
    ctx4 = {"data_dir": tmp_path}
    for blk in prep4.blocks:
        recipes_bulk.bulk_condition(root4, blk, ctx4)
    assert used4 == [("D__first", "qc")]
    assert ctx4.get("prefix_sources") == {"D__second": "D__first"}


def test_b2_reused_step_audit_reverification_and_independence(tmp_path, monkeypatch, capsys):
    # 1. Negative: mismatched producer call causes consumer step param_mismatch AND review --step run exits non-zero.
    root_bad = project.init_project("b2_reuse_bad", tmp_path)
    doc_bad = _two_contrast_bulk_plan(second_key="group", batch_card="bulk_batch_correction")
    doc_bad["datasets"][0]["steps"] = [
        s if s["step"] != "qc" else {"step": "qc", "card": "bulk_qc_filter"}
        for s in doc_bad["datasets"][0]["steps"]
    ]
    prep_bad = execution.prepare(doc_bad, root_bad)
    first_ex, second_ex = prep_bad.execution
    bc_first = next(s for s in first_ex["steps"] if s["step"] == "batch_correction")
    qc_first = next(s for s in first_ex["steps"] if s["step"] == "qc")

    rid = provenance.start_run(
        root_bad,
        kind="plan",
        plan=doc_bad,
        extra={"execution": prep_bad.execution, "prefix_sources": {second_ex["dataset"]: first_ex["dataset"]}},
    )
    sid1 = provenance.begin_step(root_bad, methods.get("bulk_qc_filter"), first_ex["dataset"], dict(qc_first["expected_params"]))
    provenance.end_step(root_bad, sid1, "done")
    sid2 = provenance.begin_step(root_bad, methods.get("bulk_batch_correction"), first_ex["dataset"], dict(bc_first["expected_params"]))
    provenance.end_step(root_bad, sid2, "done")
    provenance.finish_run(root_bad, "done")

    run_bad = provenance.load_run(root_bad, rid)
    bad_row = next(r for r in run_bad["execution_audit"]["steps"] if r["dataset"] == second_ex["dataset"] and r["step"] == "batch_correction")
    assert bad_row["status"] == "param_mismatch"
    assert any(m["field"] == "condition_key" for m in bad_row["param_mismatches"])

    rv_bad = review.review(root_bad, only=review.STEP_SECTIONS["run"], save=False)
    assert rv_bad["verdict"] == "block"
    assert any(
        i["level"] == "block" and second_ex["dataset"] in i["msg"] and "batch_correction" in i["msg"] and "condition_key" in i["msg"]
        for i in rv_bad["items"]
    )
    with pytest.raises(SystemExit) as exc_bad:
        cli.main(["review", str(root_bad), "--step", "run", "--no-save"])
    assert exc_bad.value.code == 1
    out_bad = capsys.readouterr().out
    assert second_ex["dataset"] in out_bad and "batch_correction" in out_bad and "condition_key" in out_bad

    # 2. Missing actual-call evidence (params=None on default-only step) emits unverifiable_params warning.
    root_unv = project.init_project("b2_unverifiable", tmp_path)
    doc_unv = _bulk_plan()
    doc_unv["datasets"][0]["params"] = {}
    prep_unv = execution.prepare(doc_unv, root_unv)
    qc_unv = next(s for s in prep_unv.execution[0]["steps"] if s["step"] == "qc")
    rid_unv = provenance.start_run(root_unv, kind="plan", plan=doc_unv, extra={"execution": prep_unv.execution})
    (root_unv / provenance.RUNS / rid_unv / "steps.jsonl").write_text(
        json.dumps(
            {
                "id": "s001",
                "dataset": "D",
                "card": "bulk_qc_filter",
                "card_version": qc_unv["card_version"],
                "params": None,
                "status": "done",
            }
        )
        + "\n",
        encoding="utf-8",
    )
    provenance.finish_run(root_unv, "done")
    run_unv = provenance.load_run(root_unv, rid_unv)
    unv_row = run_unv["execution_audit"]["steps"][0]
    assert unv_row["unverifiable_params"]["min_count"]["reason"] == "unrecorded_params"
    warns = review.check_execution(root_unv)
    assert any(i["level"] == "warn" and "min_count" in i["msg"] for i in warns)

    # 3. Audit independence: injecting a mismatched parameter into mock method call while expected_params is unchanged fails review.
    root_ind = project.init_project("b2_audit_indep", tmp_path)
    doc_ind = _two_contrast_bulk_plan(second_key="condition", batch_card="bulk_batch_correction")
    doc_ind["datasets"][0]["steps"] = [
        s if s["step"] != "qc" else {"step": "qc", "card": "bulk_qc_filter"}
        for s in doc_ind["datasets"][0]["steps"]
    ]
    doc_ind["datasets"][0]["contrasts"][1] = {"name": "second", "key": "condition", "reference": "A", "treated": "C"}
    doc_ind["datasets"][0]["samples"][-1]["condition"] = "C"
    doc_ind["datasets"][0]["samples"][-2]["condition"] = "C"

    def mismatch_recipe(proj, block, ctx):
        def _prep():
            qc_c = methods.get("bulk_qc_filter")
            qc_exp = next(s for s in execution.prepare(doc_ind, proj).execution[0]["steps"] if s["step"] == "qc")["expected_params"]
            s1 = provenance.begin_step(proj, qc_c, block["id"], dict(qc_exp))
            provenance.end_step(proj, s1, "done")

            bc_c = methods.get("bulk_batch_correction")
            bc_exp = next(s for s in execution.prepare(doc_ind, proj).execution[0]["steps"] if s["step"] == "batch_correction")["expected_params"]
            # Inject mismatch on batch_key while expected_params remains unchanged!
            s2 = provenance.begin_step(proj, bc_c, block["id"], {**bc_exp, "batch_key": "tampered_batch"})
            provenance.end_step(proj, s2, "done")
            return ad.AnnData(np.ones((2, 2)))

        recipes.contrast_prefix(proj, block, ctx, _prep)
        return {"id": block["id"]}

    monkeypatch.setitem(recipes.RECIPES, "bulk_condition", mismatch_recipe)
    recipes.run_plan(root_ind, doc_ind)
    with pytest.raises(SystemExit) as exc_ind:
        cli.main(["review", str(root_ind), "--step", "run", "--no-save"])
    assert exc_ind.value.code == 1
    assert "batch_key" in capsys.readouterr().out

    # 4. Positive: matching reused steps pass with status == "reused" and review --step run exits 0.
    root_ok = project.init_project("b2_reuse_ok", tmp_path)

    def matching_recipe(proj, block, ctx):
        def _prep():
            qc_c = methods.get("bulk_qc_filter")
            qc_exp = next(s for s in execution.prepare(doc_ind, proj).execution[0]["steps"] if s["step"] == "qc")["expected_params"]
            s1 = provenance.begin_step(proj, qc_c, block["id"], dict(qc_exp))
            provenance.end_step(proj, s1, "done")

            bc_c = methods.get("bulk_batch_correction")
            bc_exp = next(s for s in execution.prepare(doc_ind, proj).execution[0]["steps"] if s["step"] == "batch_correction")["expected_params"]
            s2 = provenance.begin_step(proj, bc_c, block["id"], dict(bc_exp))
            provenance.end_step(proj, s2, "done")
            return ad.AnnData(np.ones((2, 2)))

        recipes.contrast_prefix(proj, block, ctx, _prep)
        return {"id": block["id"]}

    monkeypatch.setitem(recipes.RECIPES, "bulk_condition", matching_recipe)
    recipes.run_plan(root_ok, doc_ind)
    run_ok = provenance.load_run(root_ok, provenance.list_runs(root_ok)[0]["id"])
    reused_rows = [r for r in run_ok["execution_audit"]["steps"] if r["dataset"] == "D__second" and r["step"] in ("qc", "batch_correction")]
    assert len(reused_rows) == 2
    assert all(r["status"] == "reused" and r["reused_from"] == "D__first" for r in reused_rows)
    with pytest.raises(SystemExit) as exc_ok:
        cli.main(["review", str(root_ok), "--step", "run", "--no-save"])
    assert exc_ok.value.code == 0
    capsys.readouterr()


def test_b2_parent_dataset_reference_audit(tmp_path, monkeypatch):
    def _make_ref_plan():
        sc = {
            "id": "S",
            "gse": "local",
            "organism": "Mus musculus",
            "modality": "scRNA-seq",
            "recipe": "sc_condition",
            "samples": [
                {"sample": f"c{i}", "gsm": f"GSM{i}", "condition": c, "group": g, "reader": "10x_mtx", "files": ["x"]}
                for i, (c, g) in enumerate(zip("AABB", "XYXY"))
            ],
            "contrasts": [
                {"name": "first", "key": "condition", "reference": "A", "treated": "B"},
                {"name": "second", "key": "group", "reference": "X", "treated": "Y"},
            ],
            "params": {"doublets": False, "annotation": {"markers": {"T": ["Cd3d"]}}},
            "steps": [{"step": "de", "card": None}],
        }
        bulk = _bulk_plan()["datasets"][0]
        bulk["id"] = "B"
        bulk["steps"] = [
            {"step": "deconvolution", "card": "bulk_deconvolution_music"},
            {"step": "de", "card": None},
            {"step": "enrichment", "card": None},
            {"step": "activity", "card": None},
        ]
        bulk["params"] = {"deconvolution": {"reference": "S"}}
        return {"status": "approved", "datasets": [sc, bulk]}

    def _run_with_ref_dataset(name: str, actual_ref_ds: str):
        sub = project.init_project(name, tmp_path)
        doc = _make_ref_plan()
        prepared = execution.prepare(doc, sub)
        assert not prepared.problems, prepared.problems
        bulk_block = prepared.blocks[-1]

        ref_obj = ad.AnnData(np.ones((4, 3), dtype=float))
        ref_obj.uns["dataset"] = actual_ref_ds
        ctx = {"data_dir": tmp_path, "adata": {"S": ref_obj}}

        def fake_bulk_obs(block):
            obs = pd.DataFrame(block["samples"])[["sample", "condition", "batch"]].copy()
            obs.index = obs["sample"].tolist()
            return ad.AnnData(np.ones((len(obs), 3), dtype=float), obs=obs)

        def fake_step_card(proj, blk, step, card_id, obj, dataset, **kw):
            card = methods.get(card_id)
            if step == "deconvolution":
                ref_arg = provenance.RuntimeValue(kw["reference"], "upstream_dataset:S")
                sid = provenance.begin_step(proj, card, dataset, {**methods.parameters(card), **kw, "reference": ref_arg})
                provenance.end_step(proj, sid, "done")
                tdir = proj / "results" / "tables" / dataset
                tdir.mkdir(parents=True, exist_ok=True)
                (tdir / "deconvolution.csv").write_text("condition,cell_type,fraction\nA,T,0.5\nB,T,0.5\n", encoding="utf-8")
                obj.uns["deconvolution"] = {"n_genes": 3}
                return obj
            sid = provenance.begin_step(proj, card, dataset, {**methods.parameters(card), **kw})
            provenance.end_step(proj, sid, "done")
            return obj

        monkeypatch.setattr(recipes_bulk, "load_bulk", lambda p, b, *a: fake_bulk_obs(b))
        monkeypatch.setattr(recipes_bulk, "run_step_card", fake_step_card)
        monkeypatch.setattr(recipes_bulk.gate, "guard", lambda p, b, summary, fig: summary)

        # Partial execution: only B in rec["execution"] so parent_of must come from plan.yaml!
        rid = provenance.start_run(sub, kind="plan", plan=doc, argv=["bioflow"], extra={"execution": [prepared.execution[-1]]})
        recipes_bulk.bulk_condition(sub, bulk_block, ctx)
        provenance.finish_run(sub, "done")
        return sub, provenance.load_run(sub, rid)

    # Positive: valid parent reference S backed by S__first passes and records requested_dataset + producer_dataset.
    sub_ok, run_ok = _run_with_ref_dataset("b2_parent_ok", "S__first")
    dec_ok = next(r for r in run_ok["execution_audit"]["steps"] if r["step"] == "deconvolution")
    assert dec_ok["status"] == "done"
    assert dec_ok["runtime_params"]["reference"]["requested_dataset"] == "S"
    assert dec_ok["runtime_params"]["reference"]["producer_dataset"] == "S__first"
    with pytest.raises(SystemExit) as exc_ok:
        cli.main(["review", str(sub_ok), "--step", "run", "--no-save"])
    assert exc_ok.value.code == 0

    # Negative: unrelated dataset and prefix-only lookalikes are blocked with param_mismatch (rewritten).
    for bad_ds in ("OTHER", "S_other", "S2", "S__fake"):
        sub_bad, run_bad = _run_with_ref_dataset(f"b2_parent_bad_{bad_ds}", bad_ds)
        dec_bad = next(r for r in run_bad["execution_audit"]["steps"] if r["step"] == "deconvolution")
        assert dec_bad["status"] == "param_mismatch", (bad_ds, dec_bad)
        assert dec_bad["param_mismatches"][0]["kind"] == "rewritten"
        assert dec_bad["param_mismatches"][0]["expected"] == "S"
        assert dec_bad["param_mismatches"][0]["actual"] == bad_ds
        with pytest.raises(SystemExit) as exc_bad:
            cli.main(["review", str(sub_bad), "--step", "run", "--no-save"])
        assert exc_bad.value.code == 1


def test_b3_sensitive_info_redaction_and_truncation_safety(tmp_path, monkeypatch):
    root = project.init_project("b3_redact", tmp_path)
    tok_160 = "BOUNDARY_160_SECRET_9911"
    tok_300 = "BOUNDARY_300_SECRET_8822"
    tok_dec = "DECISION_SECRET_7733"
    tok_cred = "CRED_ARG_SECRET_6644"
    tok_shared = "SHARED_SECRET_5555"

    url_160 = "https://example.invalid/" + ("a" * 95) + f"?token={tok_160}"
    url_300 = "https://example.invalid/" + ("b" * 235) + f"?token={tok_300}"

    decisions.record(root, "D:note", "notify", f"Read {url_160}", detail=f"Token bearer Bearer {tok_dec}_longtoken")

    fake = tmp_path / "fake_fail_card"
    fake.mkdir()
    (fake / "run.py").write_text(
        "def run(adata, project=None, **params):\n"
        "    if params.get('fail_now'):\n"
        "        raise RuntimeError('unable to read ' + params['url'])\n"
        "    return adata\n",
        encoding="utf-8",
    )
    card = {**methods.get("bulk_qc_filter"), "_dir": fake, "id": "test_redact_log"}
    monkeypatch.setattr(methods, "get", lambda cid: card if cid == "test_redact_log" else methods.load_cards()[0])
    monkeypatch.setattr(methods, "check_requires", lambda *a: [])
    doc = _bulk_plan()
    doc["datasets"][0]["params"]["qc"] = {
        "min_count": 7,
        "sample_key": "sample",
        "batch_key": "batch",
        "condition_key": "condition",
        "group_key": "group",
        "cluster_key": "cluster",
        "api_key": tok_shared,
        "url": url_160,
    }

    rid = provenance.start_run(
        root,
        kind="plan",
        plan=doc,
        argv=["bioflow", "origin", "rerun", str(root), f"--credential=api_key={tok_cred}", "--credentials", tok_cred],
    )
    # 1. Failure cases spanning 160 and 300 char truncation boundaries.
    for bad_url in (url_160, url_300):
        with pytest.raises(RuntimeError, match="unable to read"):
            methods.run("test_redact_log", _spatial_adata(_spatial_block()), root, dataset="D", fail_now=True, url=bad_url)
        quality.record_attempt(root, rid, "D", "B vs A", f"failed: RuntimeError: unable to read {bad_url}")

    # 2. Success case preserving normal *_key params while redacting secrets.
    methods.run(
        "test_redact_log",
        _spatial_adata(_spatial_block()),
        root,
        dataset="D",
        fail_now=False,
        url=url_160,
        sample_key="sample",
        batch_key="batch",
        condition_key="condition",
        group_key="group",
        cluster_key="cluster",
        api_key=tok_shared,
    )
    # 3. Reuse case via shared.store + shared.restore.
    sig = shared.signature({"id": "D", "secret_probe": tok_shared})
    adata_s = _spatial_adata(_spatial_block())
    shared.store(root, "D", "annotated", sig, adata_s, {"api_key": tok_shared, "condition_key": "condition"})
    assert shared.restore(root, "D", "annotated", sig) is not None
    provenance.finish_run(root, "done", extra={"last_error": f"https://u:{tok_dec}@example.invalid/x"})

    run_dir = root / provenance.RUNS / rid
    steps_path = run_dir / "steps.jsonl"
    progress_path = root / "progress.md"
    assert steps_path.is_file() and progress_path.is_file()

    # Diagnostic context preserved, zero secret prefixes leaked across all artifacts.
    steps_txt = steps_path.read_text(encoding="utf-8")
    progress_txt = progress_path.read_text(encoding="utf-8")
    assert "RuntimeError: unable to read https://example.invalid/" in steps_txt
    assert "RuntimeError: unable to read https://example.invalid/" in progress_txt

    targets = [
        run_dir / "run.json",
        run_dir / "plan.yaml",
        run_dir / "decisions.yaml",
        steps_path,
        progress_path,
        root / "results" / "attempts.jsonl",
        root / "results" / "run_params.jsonl",
    ]
    for fp in targets:
        assert fp.is_file(), f"missing {fp}"
        text = fp.read_text(encoding="utf-8")
        for secret_prefix in ("BOUNDARY_160", "BOUNDARY_300", "DECISION_SECRET", "CRED_ARG_SECRET", "SHARED_SECRET"):
            assert secret_prefix not in text, f"leaked {secret_prefix} in {fp.name}"

    # Verify --credential CLI argv redaction and normal business keys preserved unredacted.
    run_rec = json.loads((run_dir / "run.json").read_text(encoding="utf-8"))
    assert run_rec["argv"][-3:] == ["--credential=[REDACTED]", "--credentials", "[REDACTED]"]
    rp_lines = [json.loads(line) for line in (root / "results" / "run_params.jsonl").read_text(encoding="utf-8").splitlines()]
    ok_rp = next(r for r in rp_lines if r["status"] == "done")
    for biz_key, expected_val in (
        ("sample_key", "sample"),
        ("batch_key", "batch"),
        ("condition_key", "condition"),
        ("group_key", "group"),
        ("cluster_key", "cluster"),
    ):
        assert ok_rp["params"][biz_key] == expected_val
    assert ok_rp["params"]["api_key"] == "[REDACTED]"


def test_b3_shared_metadata_redaction_without_cache_collision(tmp_path):
    root = project.init_project("b3_shared_no_collide", tmp_path)

    def _block_with_secrets(token: str, api_key: str) -> dict:
        b = _spatial_block(
            {
                "qc": {"nmads": 4, "api_key": api_key},
                "annotation": {"markers": {"group1": ["a"]}, "resolution": 0.3},
            }
        )
        b["samples"][0]["files"] = [f"https://example.invalid/mock.csv?token={token}"]
        return b

    b_a = _block_with_secrets("SECRET_A_111111", "KEY_A_222222")
    b_a_same = _block_with_secrets("SECRET_A_111111", "KEY_A_222222")
    b_b_tok = _block_with_secrets("SECRET_B_333333", "KEY_A_222222")
    b_c_key = _block_with_secrets("SECRET_A_111111", "KEY_B_444444")

    ctx = {"data_dir": root, "checkpoint": True, "resume": False}
    _, sig_a, settings_a = recipes._shared_start(root, b_a, ctx)
    _, sig_a2, _ = recipes._shared_start(root, b_a_same, ctx)
    _, sig_b, _ = recipes._shared_start(root, b_b_tok, ctx)
    _, sig_c, _ = recipes._shared_start(root, b_c_key, ctx)

    # Identical secret-bearing inputs reuse cache; distinct secrets must NEVER collide onto one signature.
    assert sig_a == sig_a2
    assert len({sig_a, sig_b, sig_c}) == 3

    h5 = shared.store(root, b_a["id"], "annotated", sig_a, _spatial_adata(b_a), settings_a)
    assert h5 is not None
    meta = json.loads(h5.with_suffix(".json").read_text(encoding="utf-8"))
    meta_raw = h5.with_suffix(".json").read_text(encoding="utf-8")
    assert "SECRET_A_111111" not in meta_raw and "KEY_A_222222" not in meta_raw
    assert meta["settings"]["recipe"] == "spatial_condition"
    assert "[REDACTED]" in meta["settings"]["samples"][0]["files"][0]

    # Identical secret-bearing input hits shared cache; distinct secret-bearing inputs miss.
    assert recipes._shared_start(root, b_a_same, {"data_dir": root})[0] is not None
    assert recipes._shared_start(root, b_b_tok, {"data_dir": root})[0] is None
    assert recipes._shared_start(root, b_c_key, {"data_dir": root})[0] is None


def test_b3_origin_rerun_credential_validation_and_rebinding(tmp_path, monkeypatch, capsys):
    # Shared mocks for rerun flow (no real downloads or external env checks).
    monkeypatch.setattr(provenance, "env_check", lambda *a: {"diff": {}})
    monkeypatch.setattr(provenance, "compare", lambda *a: {"a": "1", "b": "2", "count": {}, "reproduced": True, "env": {}, "seed": [0, 0], "plan_same": True, "files": []})
    monkeypatch.setattr(cli, "_print_compare", lambda *a: None)

    # 1. Positive 1: historical plan without sensitive credentials reruns normally once.
    root_clean = project.init_project("b3_rerun_clean", tmp_path)
    clean_plan = {"status": "approved", "datasets": [_spatial_block()]}
    rid_clean = provenance.start_run(root_clean, kind="plan", plan=clean_plan, argv=["bioflow"])
    provenance.finish_run(root_clean)
    calls_clean = []
    monkeypatch.setattr(recipes, "run_plan", lambda p, doc, *a, **kw: (calls_clean.append(deepcopy(doc)), {"S": {}})[1])
    cli.main(["origin", "rerun", str(root_clean), rid_clean])
    assert len(calls_clean) == 1

    # 2. Negative: redacted placeholders (exact field, URL query, URL userinfo) block with 0 executions/downloads/runs.
    root_redacted = project.init_project("b3_rerun_blocked", tmp_path)
    secret_plan = {"status": "approved", "datasets": [_spatial_block()]}
    secret_plan["datasets"][0]["samples"][0]["files"] = ["https://example.invalid/mock.csv?token=TOP_SECRET_TOK_1"]
    secret_plan["datasets"][0]["samples"][1]["files"] = ["https://alice:TOP_SECRET_PASS_2@example.invalid/s1.csv"]
    secret_plan["datasets"][0]["params"]["qc"] = {"api_key": "sk-live-secret-placeholder-3"}
    rid_redacted = provenance.start_run(root_redacted, kind="plan", plan=secret_plan, argv=["bioflow"])
    provenance.finish_run(root_redacted)

    exec_calls = []
    dl_calls = []
    monkeypatch.setattr(recipes, "run_plan", lambda *a, **kw: exec_calls.append(a))
    monkeypatch.setattr(io, "download", lambda *a, **kw: dl_calls.append(a))
    before_runs = len(provenance.list_runs(root_redacted))
    with pytest.raises(SystemExit) as exc_blk:
        cli.main(["origin", "rerun", str(root_redacted), rid_redacted])
    assert exc_blk.value.code != 0
    err_txt = capsys.readouterr().err
    assert "[REDACTED]" in err_txt or "redacted" in err_txt.lower()
    assert exec_calls == [] and dl_calls == []
    assert len(provenance.list_runs(root_redacted)) == before_runs

    # 3. Positive 2: valid credential re-binding (--credential KEY=VALUE & dotted path, plus --plan <file>) succeeds once & logs stay redacted.
    rebound_docs = []

    def mock_run_plan_and_log(proj, doc, *a, **kw):
        rebound_docs.append(deepcopy(doc))
        new_rid = provenance.start_run(proj, kind="plan", plan=doc)
        sid = provenance.begin_step(proj, methods.get("bulk_qc_filter"), "S", {"api_key": doc["datasets"][0]["params"]["qc"]["api_key"]})
        provenance.end_step(proj, sid, "done")
        provenance.finish_run(proj, "done")
        return {"S": {"run_id": new_rid}}

    monkeypatch.setattr(recipes, "run_plan", mock_run_plan_and_log)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "bioflow",
            "origin",
            "rerun",
            str(root_redacted),
            rid_redacted,
            "--credential",
            "token=FRESH_TOK_AAA",
            "--credential=userinfo=bob:FRESH_PASS_BBB",
            "--credential",
            "datasets[0].params.qc.api_key=sk-fresh-rebound-ccc-999999",
        ],
    )
    cli.main(
        [
            "origin",
            "rerun",
            str(root_redacted),
            rid_redacted,
            "--credential",
            "token=FRESH_TOK_AAA",
            "--credential",
            "userinfo=bob:FRESH_PASS_BBB",
            "--credential",
            "datasets[0].params.qc.api_key=sk-fresh-rebound-ccc-999999",
        ]
    )
    assert len(rebound_docs) == 1
    ran_doc = rebound_docs[0]
    assert ran_doc["datasets"][0]["samples"][0]["files"] == ["https://example.invalid/mock.csv?token=FRESH_TOK_AAA"]
    assert ran_doc["datasets"][0]["samples"][1]["files"] == ["https://bob:FRESH_PASS_BBB@example.invalid/s1.csv"]
    assert ran_doc["datasets"][0]["params"]["qc"]["api_key"] == "sk-fresh-rebound-ccc-999999"

    newest_rid = provenance.list_runs(root_redacted)[0]["id"]
    newest_dir = root_redacted / provenance.RUNS / newest_rid
    for fname in ("run.json", "plan.yaml", "steps.jsonl"):
        content = (newest_dir / fname).read_text(encoding="utf-8")
        for secret in ("FRESH_TOK_AAA", "FRESH_PASS_BBB", "sk-fresh-rebound-ccc-999999"):
            assert secret not in content, f"rebound secret leaked into {fname}"

    # Also verify --plan <clean_file> path succeeds once and keeps logs redacted.
    clean_file = tmp_path / "clean_rerun_plan.yaml"
    clean_file.write_text(yaml.safe_dump(secret_plan, sort_keys=False), encoding="utf-8")
    rebound_docs.clear()
    cli.main(["origin", "rerun", str(root_redacted), rid_redacted, "--plan", str(clean_file)])
    assert len(rebound_docs) == 1
    plan_run_dir = root_redacted / provenance.RUNS / provenance.list_runs(root_redacted)[0]["id"]
    for fname in ("run.json", "plan.yaml", "steps.jsonl"):
        content = (plan_run_dir / fname).read_text(encoding="utf-8")
        for secret in ("TOP_SECRET_TOK_1", "TOP_SECRET_PASS_2", "sk-live-secret-placeholder-3"):
            assert secret not in content, f"clean plan secret leaked into {fname}"
