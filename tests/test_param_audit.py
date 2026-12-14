"""Stage 2 (A1-A4) regression tests for parameter resolution, runtime provenance, secret redaction, and audit."""
from __future__ import annotations

import json
import subprocess

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import yaml

from bioflow import cli, decisions, execution, methods, plan, project, provenance, recipes, recipes_bulk, review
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
