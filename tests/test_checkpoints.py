import json
import pytest

from bioflow import notebook, project, provenance as pv, recipes, shared

ad = pytest.importorskip("anndata")
from scipy import sparse


def test_resume_after_annotation_failure_and_orphan_prune(tmp_path, monkeypatch):
    topic = project.init_project("checkpoint", tmp_path)
    notebook.init_notebook(topic)
    calls = []
    d = {"id": "D", "samples": [], "recipe": "sc_condition", "params": {"doublets": False}}
    ctx = {"seed": 12, "data_dir": tmp_path, "checkpoint": True}
    matrix = sparse.csr_matrix([[1.0, 0.0], [0.0, 2.0]])
    monkeypatch.setattr(recipes, "load_dataset", lambda *args: ad.AnnData(matrix.copy()))

    def run(project_dir, block, slot, card, obj, ds, **kwargs):
        calls.append(slot)
        if slot == "annotation" and calls.count(slot) == 1:
            notebook.set_step(project_dir, ds, "03_annotation", "failed", method=card, note="boom")
            raise RuntimeError("annotation failed")
        obj.X = obj.X * 2
        out = recipes._tables(project_dir, ds)
        (out / (slot + ".csv")).write_text(f"sum\n{obj.X.sum()}\n", encoding="utf-8")
        notebook.set_step(project_dir, ds, "01_qc_preprocessing" if slot == "qc" else "03_annotation", "done", method=card)
        return obj

    monkeypatch.setattr(recipes, "run_step_card", run)
    with pytest.raises(RuntimeError, match="annotation failed"):
        recipes._sc_prefix(topic, d, ctx, None, {})
    qc = recipes._tables(topic, "D") / "qc.csv"
    first = qc.read_bytes()
    qc.unlink()
    resumed = recipes._sc_prefix(topic, d, dict(ctx, resume=True), None, {})
    assert calls == ["qc", "normalize", "annotation", "annotation"]
    assert sparse.issparse(resumed.X) and qc.read_bytes() == first
    fresh = recipes._sc_prefix(topic, d, dict(ctx, checkpoint=False), None, {})
    assert (fresh.X != resumed.X).nnz == 0

    rows = shared.cache(topic, prune=True, keep_latest=0)
    assert rows and all(x["protected"] and not x["removed"] for x in rows)
    next((topic / "results/checkpoints/D").glob("qc")).unlink()
    # Also plant an orphaned .h5ad lacking .json to verify orphan cleanup
    orphan = topic / "data/processed/D/checkpoints/orphan_deadbeef.h5ad"
    orphan.write_bytes(b"orphan")
    pruned = shared.cache(topic, True, 0)
    assert sum(x["removed"] for x in pruned) == 2
    assert not orphan.exists()


def test_share_false_isolates_checkpoints_between_subtopics(tmp_path, monkeypatch):
    prog = project.init_project("iso", tmp_path)
    notebook.init_notebook(prog)
    sub = project.new_topic(prog, "Subtopic", slug="sub")
    notebook.init_notebook(sub)
    d = {"id": "D", "samples": [], "recipe": "sc_condition", "params": {"doublets": False}}
    ctx_noshare = {"seed": 1, "data_dir": tmp_path, "checkpoint": True, "share": False}
    monkeypatch.setattr(recipes, "load_dataset", lambda *args: ad.AnnData(sparse.csr_matrix([[1.0, 2.0]])))
    calls = []
    monkeypatch.setattr(recipes, "run_step_card", lambda p, blk, slot, *a, **k: (calls.append((p.name, slot)), a[1])[1])
    recipes._sc_prefix(prog, d, ctx_noshare, None, {})
    assert not (prog / "data/processed/D/checkpoints").exists()
    # Subtopic with share=False must not reuse prog's isolated checkpoints
    calls.clear()
    recipes._sc_prefix(sub, d, dict(ctx_noshare, checkpoint=False, resume=True), None, {})
    assert len(calls) == 3


def test_spatial_signatures_and_directory_input_invalidation(tmp_path):
    topic = project.init_project("spatial-cp", tmp_path)
    mtx_dir = tmp_path / "mtx"
    mtx_dir.mkdir()
    (mtx_dir / "matrix.mtx").write_text("v1", encoding="utf-8")
    ctx = {"checkpoint": True, "seed": 42, "data_dir": tmp_path}
    block = {
        "id": "slide",
        "recipe": "spatial_condition",
        "samples": [{"sample": "S1", "files": [str(mtx_dir)]}],
        "params": {"domains": {"resolution": 1}},
    }
    first = recipes._checkpoint_runner(topic, block, ctx).signatures
    block["params"]["domains"]["resolution"] = 2
    second = recipes._checkpoint_runner(topic, block, ctx).signatures
    assert first["normalized"] == second["normalized"] and first["annotated"] != second["annotated"]
    # Modifying a file inside a directory input must invalidate all stage signatures
    (mtx_dir / "matrix.mtx").write_text("v2_updated_bytes", encoding="utf-8")
    after_dir_edit = recipes._checkpoint_runner(topic, block, ctx).signatures
    assert all(second[k] != after_dir_edit[k] for k in second)
    ctx["seed"] = 0
    third = recipes._checkpoint_runner(topic, block, ctx).signatures
    assert all(after_dir_edit[k] != third[k] for k in after_dir_edit)


def test_step_telemetry_and_idempotent_import(tmp_path):
    topic = project.init_project("timing", tmp_path)
    rid = pv.start_run(topic)
    sid = pv.begin_step(topic, {"id": "timed"}, "sample", {})
    pv.end_step(topic, sid, "done")
    snap = {"run": "prev", "steps": [{"id": "s001", "dataset": "sample", "card": "qc", "status": "done"}], "inputs": []}
    pv.import_dataset(topic, "sample", snap, "main", "abc1234567")
    pv.import_dataset(topic, "sample", snap, "main", "abc1234567")  # retry within same run must not duplicate
    pv.finish_run(topic)
    rec = json.loads((topic / pv.RUNS / rid / "run.json").read_text(encoding="utf-8"))
    (metric,) = rec["step_metrics"]
    assert metric["id"] == sid and metric["dataset"] == "sample" and metric["duration_s"] >= 0 and metric["peak_rss_mb"] > 0
    steps = pv._jsonl(topic / pv.RUNS / rid / "steps.jsonl")
    assert len([s for s in steps if s.get("reused_from")]) == 1
