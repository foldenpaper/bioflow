"""Regression tests for plan, review, cache, card lifecycle and R transport."""

import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from bioflow import arena, cli, methods, plan, project, provenance, rcall, recipes, shared


@pytest.fixture(autouse=True)
def isolated_projects(tmp_path, monkeypatch):
    monkeypatch.setenv("BIOFLOW_OFFLINE", "1")
    monkeypatch.setenv("BIOFLOW_PROJECTS", str(tmp_path))
    monkeypatch.setenv("BIOFLOW_CACHE", str(tmp_path / "cache"))


def test_unknown_method_is_detected_before_execution():
    """手动编辑的方案若拼错了方法卡 ID，应在方案检查时报告。"""
    unknown_id = "missing_method_for_review"
    block = {
        "id": "D",
        "recipe": "bulk_condition",
        "modality": "bulk RNA-seq",
        "counts": {"source": "local"},
        "samples": [
            {"sample": f"s{i}", "condition": group} for i, group in enumerate("AAABBB")
        ],
        "contrast": {"reference": "A", "treated": "B"},
        "steps": [{"step": "de", "card": unknown_id}],
    }
    issues = plan.check({"status": "approved", "datasets": [block]})
    assert any(unknown_id in issue for issue in issues), issues


def test_unreadable_gate_prevents_success(tmp_path, capsys):
    """即使另一个数据集的 JSON 损坏，也应保留已发现的问题并返回非零状态。"""
    root = project.init_project("review", tmp_path)
    folder = root / "results" / "gate"
    folder.mkdir(parents=True, exist_ok=True)
    blocked = {"dataset": "A", "issues": [{"level": "block", "zh": "已知阻断项"}]}
    (folder / "A.json").write_text(json.dumps(blocked), encoding="utf-8")
    (folder / "B.json").write_text("{", encoding="utf-8")

    with pytest.raises(SystemExit) as exit_info:
        cli.main(["review", str(root), "--step", "run", "--json", "--no-save"])
    report = json.loads(capsys.readouterr().out)
    assert exit_info.value.code != 0, (report["verdict"], report["errors"])
    assert report["verdict"] != "pass"
    assert any("已知阻断项" in item["msg"] for item in report["items"])


def test_swapping_values_between_ids_is_not_reproducible(tmp_path):
    """换序可接受，但 ID 对应的值改变时必须能识别。"""
    root = project.init_project("compare", tmp_path)
    table = root / "results" / "tables" / "scores.csv"

    def record(rows):
        run_id = provenance.start_run(root, seed=0, argv=[])
        try:
            table.write_text("id,score\n" + rows, encoding="utf-8")
            assert provenance.record_output(root, table) is not None
        finally:
            provenance.finish_run(root)
        return run_id

    original = record("A,2\nB,-2\n")
    swapped = record("A,-2\nB,2\n")
    comparison = provenance.compare(root, original, swapped)
    assert not comparison["reproduced"], comparison["files"]


def test_r_dataframe_round_trip_preserves_text_ids(tmp_path):
    """原样回传字符串行名、编号、文字 NA 和数值，不能让 CSV 推断改写标识。"""
    missing = rcall.missing([])
    if missing:
        pytest.skip("Missing " + ", ".join(missing))

    frame = pd.DataFrame(
        {"code": ["001", "002"], "label": ["NA", "text"], "flag": [True, False], "value": [0.25, -2.5]},
        index=["001", "002"],
    )
    script = tmp_path / "echo.R"
    script.write_text(
        """
main <- function(inp, params) {
  x <- inp$frame
  stopifnot(is.logical(x$flag))
  list(
    tables = list(echo = x),
    values = list(ids = rownames(x), code = x$code, label = x$label, flag = x$flag)
  )
}
""",
        encoding="utf-8",
    )
    result = rcall.run_script(script, {"frame": frame}, tag="echo", timeout=60)
    assert result["values"] == {
        "ids": frame.index.tolist(),
        "code": frame["code"].tolist(),
        "label": frame["label"].tolist(),
        "flag": frame["flag"].tolist(),
    }
    pd.testing.assert_frame_equal(result["tables"]["echo"], frame, check_dtype=False)


@pytest.mark.parametrize("change", ["file_contents", "integration_parameter"])
def test_resume_rejects_stale_shared_snapshot(tmp_path, change):
    """检查用户实际经过的共享缓存入口，包含 --resume 的优先级。"""
    ad = pytest.importorskip("anndata")
    root = project.init_project("resume", tmp_path)
    source = tmp_path / "source.txt"
    source.write_text("first", encoding="utf-8")
    block = {
        "id": "D",
        "recipe": "sc_condition",
        "samples": [{"sample": "S", "files": [str(source)]}],
        "steps": [{"step": "integration", "card": "harmony_integration"}],
        "params": {"integration": {"batch_key": "batch"}},
    }
    context = {"seed": 0, "data_dir": tmp_path, "share": True}
    _, signature, settings = recipes._shared_start(root, block, context)
    placeholder = ad.AnnData(np.ones((1, 1), dtype=np.float32))
    assert shared.store(root, "D", "annotated", signature, placeholder, settings)
    if change == "file_contents":
        source.write_text("second version", encoding="utf-8")
    else:
        block["params"]["integration"]["batch_key"] = "sample"

    reused, new_signature, _ = recipes._shared_start(root, block, dict(context, resume=True))
    assert reused is None, (change, signature, new_signature)


@pytest.fixture
def copied_card(tmp_path):
    source = methods.CARDS / "bulk_deseq2"
    destination = tmp_path / "methods" / source.name
    shutil.copytree(source, destination)
    return destination


def test_r_source_is_part_of_card_version(copied_card):
    """只改 R 文件内容时，步骤记录的代码摘要也应改变。"""
    card = {"id": copied_card.name, "_dir": copied_card}
    before = provenance.card_version(card)["code"]
    with (copied_card / "official.R").open("a", encoding="utf-8") as r_file:
        r_file.write("\nmessage('review fixture')\n")
    assert provenance.card_version(card)["code"] != before


def test_challenger_includes_the_r_source_and_spec(tmp_path, copied_card):
    """候选卡必须携带完整的运行和验证文件。"""
    candidate = arena.challenge(copied_card.name, "check file coverage", root=tmp_path)
    required = {"run.py", "official.R", "verify.yaml"}
    missing = {name for name in required if not (Path(candidate) / name).is_file()}
    assert not missing, sorted(missing)


def test_release_preserves_later_dependencies():
    from bioflow.execution import release_completed
    ctx = {"adata": {"old": 1, "ref": 2}, "contrast_prefixes": {("old", "sig"): 1}}
    release_completed(ctx, [{"params": {"deconvolution": {"reference": "ref"}}}], joint=False)
    assert ctx == {"adata": {"ref": 2}, "contrast_prefixes": {}}
    release_completed(ctx, [], joint=True)
    assert ctx["adata"]["ref"] == 2
    release_completed(ctx, [], joint=False)
    assert not ctx["adata"]


def test_managed_table_records_step_without_global_scan(tmp_path, monkeypatch):
    root = project.init_project("outputs", tmp_path)
    scans = []
    monkeypatch.setattr(provenance, "sweep", lambda *args, **kw: scans.append(kw))
    run = provenance.start_run(root, kind="plan", extra={"execution": []})
    try:
        sid = provenance.begin_step(root, {"id": "example"}, "D", {})
        with project.output_group("D"):
            project.table_path(root, "scores").write_text("score\n2\n", encoding="utf-8")
        provenance.end_step(root, sid, "done")
    finally:
        provenance.finish_run(root)
    assert not scans
    output, = provenance.load_run(root, run)["outputs"]
    assert output["step"] == sid and output["path"] == "results/tables/D/scores.csv"


def test_corrupt_snapshot_is_a_cache_miss(tmp_path):
    ad = pytest.importorskip("anndata")
    root = project.init_project("corrupt", tmp_path)
    data = ad.AnnData(np.ones((1, 1), dtype=np.float32))
    saved = shared.store(root, "D", "annotated", "test", data, {})
    saved.write_bytes(b"incomplete")
    assert shared.restore(root, "D", "annotated", "test") is None


def test_concurrent_decisions_keep_all_updates(tmp_path):
    from concurrent.futures import ThreadPoolExecutor
    from bioflow import decisions
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(lambda i: decisions.auto(tmp_path, str(i), "example"), range(8)))
    assert {item["key"] for item in decisions.load(tmp_path)} == {str(i) for i in range(8)}


def test_fingerprint_canonicalizes_multiples_of_ten_negative_zero_and_keeps_hex_ids(tmp_path):
    t1 = tmp_path / "a.csv"
    t2 = tmp_path / "b.csv"
    t3 = tmp_path / "c.csv"
    t1.write_text("id,big_hash,val,zero,small\n4829e104,1234e9999999,10,0.0,0.0001\n", encoding="utf-8")
    t2.write_text("id,big_hash,val,zero,small\n4829e104,1234e9999999,10.0,-0.0,1e-04\n", encoding="utf-8")
    t3.write_text("id,big_hash,val,zero,small\n4829e105,1234e9999999,10.0,-0.0,1e-04\n", encoding="utf-8")
    fp1, fp2, fp3 = provenance.fingerprint(t1), provenance.fingerprint(t2), provenance.fingerprint(t3)
    assert fp1 is not None and provenance.same_numbers(fp1, fp2)
    assert not provenance.same_numbers(fp1, fp3)


def test_end_step_records_log_when_memory_probe_unavailable(tmp_path, monkeypatch):
    import builtins
    real_import = builtins.__import__

    def block_mem_modules(name, *args, **kwargs):
        if name in ("resource", "psutil"):
            raise ImportError(name)
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", block_mem_modules)
    root = project.init_project("no_psutil", tmp_path)
    rid = provenance.start_run(root, kind="plan", extra={"execution": [
        {"dataset": "D", "recipe": "bulk_condition", "steps": [{"step": "qc", "card": "bulk_qc_filter"}]}
    ]})
    sid = provenance.begin_step(root, {"id": "bulk_qc_filter"}, "D", {})
    provenance.end_step(root, sid, "done")
    provenance.finish_run(root, extra={"dataset_outcomes": {"D": "done"}})
    run = provenance.load_run(root, rid)
    assert run["execution_audit"]["counts"] == {"done": 1}


def test_corrupt_run_json_blocks_review_without_hiding_quality(tmp_path):
    from bioflow import review
    root = project.init_project("corrupt_run", tmp_path)
    bad = root / provenance.RUNS / "20261213T000000Z-000001aaaa"
    bad.mkdir(parents=True)
    (bad / "run.json").write_text("{corrupt", encoding="utf-8")
    items = review.check_execution(root)
    assert any(i["level"] == "block" and "unreadable run.json" in i["msg"] for i in items)
