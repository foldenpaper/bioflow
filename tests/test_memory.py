"""Rebuildable SQLite FTS5 memory index, provenance-aware search, card profiles and stale lesson pruning."""
import json
import shutil
import threading
from http.server import ThreadingHTTPServer
from pathlib import Path
from urllib.request import Request, urlopen

import yaml

from bioflow import decisions, learn, memory, notebook as nb, notebook_server
from bioflow.project import ROOT


def _seed_workspace(tmp_path: Path):
    root = tmp_path / "repo"
    shutil.copytree(ROOT / "methods", root / "methods")
    shutil.copytree(ROOT / "skills", root / "skills")
    shutil.copy(ROOT / "AGENTS.md", root / "AGENTS.md")
    shutil.copy(ROOT / "style.json", root / "style.json")
    (root / "learn").mkdir()
    shutil.copy(ROOT / "learn" / "watch.yaml", root / "learn" / "watch.yaml")
    (root / "LESSONS.md").write_text(
        "# Lessons learned\n\n"
        "- [2026-01-01 · old project] Old unused rule about legacy threshold. Why: historical. Applies to: legacy_tool.\n"
        "- [2026-11-28 · IR liver] Kupffer 细胞高线粒体比例不要用固定 8% 阈值. Why: 肝损伤富线粒体细胞被误删. Applies to: qc_mad_filtering.\n",
        encoding="utf-8",
    )

    base = tmp_path / "projects"
    p1 = base / "liver_ir"
    p1.mkdir(parents=True)
    (p1 / "project.json").write_text(json.dumps({"topic": "Mouse liver IR injury"}), encoding="utf-8")
    nb.init_notebook(p1)
    nb.upsert_dataset(p1, "GSE1_scRNA", title="Liver single cell", modality="scRNA-seq",
                      organism="Mus musculus", status="analyzing")
    nb.set_step(p1, "GSE1_scRNA", "01", "done", "qc_mad_filtering", "1,200 x 800")
    nb.set_step(p1, "GSE1_scRNA", "04", "failed", "pseudobulk_deseq2", "low replicates")
    (p1 / "results").mkdir(parents=True, exist_ok=True)
    (p1 / "results" / "run_params.jsonl").write_text(
        json.dumps({"dataset": "GSE1_scRNA", "card": "qc_mad_filtering", "params": {"nmads": 3}}) + "\n",
        encoding="utf-8",
    )
    decisions.notify(p1, "GSE1_scRNA:qc:S1", "High mt cap adjusted", "Kupffer cell mt median 26%",
                     dataset="GSE1_scRNA", step="01")
    (p1 / "todo.md").write_text("# Todo\n- [ ] Check Kupffer markers  @2026-11-29  !\n", encoding="utf-8")
    rdir = p1 / "results" / "runs" / "r_001"
    rdir.mkdir(parents=True)
    (rdir / "run.json").write_text(json.dumps({"id": "r_001", "status": "done", "seed": 0, "datasets": ["GSE1_scRNA"]}),
                                   encoding="utf-8")
    (rdir / "reflection.json").write_text(json.dumps({
        "run_id": "r_001",
        "entries": [{"id": "GSE1_scRNA:bench_fail:pseudobulk_deseq2", "dataset": "GSE1_scRNA",
                     "category": "bench", "cause_key": "bench_fail:pseudobulk_deseq2",
                     "issue": "Only 1 replicate failed DE check", "cause": "n1", "action": "flagged",
                     "card": "pseudobulk_deseq2", "outcome": "flagged", "source": {"date": "2026-11-29"}}],
    }), encoding="utf-8")
    adir = p1 / "adhoc" / "custom_score"
    adir.mkdir(parents=True)
    (adir / "meta.yaml").write_text(yaml.safe_dump({"step": "custom_score", "slot": "03_annotation", "created": "2026-11-29"}),
                                    encoding="utf-8")

    p2 = base / "colon_dss"
    p2.mkdir(parents=True)
    (p2 / "project.json").write_text(json.dumps({"topic": "Colon DSS colitis"}), encoding="utf-8")
    nb.init_notebook(p2)
    nb.set_step(p2, "GSE2_scRNA", "01", "done", "qc_mad_filtering", "900 x 800")
    return root, base


def test_build_delete_rebuild_and_bilingual_search_with_provenance(tmp_path):
    root, base = _seed_workspace(tmp_path)
    db = tmp_path / "mem.sqlite"
    hits_log = tmp_path / "hits.jsonl"

    info1 = memory.build_index(base=base, root=root, db_path=db)
    assert db.exists() and info1["n_chunks"] > 10 and info1["n_card_history"] >= 3
    db.unlink()
    info2 = memory.build_index(base=base, root=root, db_path=db)
    assert info2["n_chunks"] == info1["n_chunks"] and info2["counts"] == info1["counts"]

    # Chinese query matches exact LESSONS.md line and project decision/todo
    zh_hits = memory.search("Kupffer 线粒体", db_path=db, base=base, root=root, hits_path=hits_log)
    assert zh_hits
    ls_hit = next(h for h in zh_hits if h["kind"] == "lesson")
    assert ls_hit["source_file"] == "LESSONS.md" and ls_hit["source_line"] == 4
    assert hits_log.exists()

    # English query with punctuation/FTS operators never crashes
    en_hits = memory.search("qc_mad_filtering AND (nmads:3) OR liver-injury!", db_path=db, base=base, root=root,
                            log_lesson_hits=False)
    assert any(h["entity_id"] == "qc_mad_filtering" for h in en_hits)

    # Reflection & adhoc chunks are indexed with normalized POSIX paths
    ref_hits = memory.search("bench_fail:pseudobulk_deseq2", kind="reflection", db_path=db, base=base, root=root,
                             log_lesson_hits=False)
    assert ref_hits and ref_hits[0]["source_file"] == "liver_ir/results/runs/r_001/reflection.json"
    assert "/" in ref_hits[0]["source_file"] and "\\" not in ref_hits[0]["source_file"]
    ad_hits = memory.search("custom_score", kind="adhoc", db_path=db, base=base, root=root, log_lesson_hits=False)
    assert ad_hits and ad_hits[0]["source_file"] == "liver_ir/adhoc/custom_score/meta.yaml"

    b = memory.brief("Kupffer", db_path=db, base=base, root=root, log_lesson_hits=False)
    assert "LESSONS.md:4" in b


def test_card_profile_aggregates_cross_project_history_and_failures(tmp_path):
    root, base = _seed_workspace(tmp_path)
    db = tmp_path / "mem.sqlite"
    prof = memory.card_profile("qc_mad_filtering", db_path=db, base=base, root=root)
    assert prof["n_projects"] == 2 and prof["n_uses"] == 2 and prof["n_failures"] == 0
    changed = [h["changed_params"] for h in prof["history"] if h["project"] == "liver_ir"]
    assert changed and changed[0].get("nmads") == 3

    de_prof = memory.card_profile("pseudobulk_deseq2", db_path=db, base=base, root=root)
    assert de_prof["n_failures"] == 1
    assert any(r["kind"] == "reflection" for r in de_prof["reflections"])


def test_stale_lesson_pruning_requires_inbox_review_and_preserves_audit(tmp_path):
    root, base = _seed_workspace(tmp_path)
    hits_log = tmp_path / "hits.jsonl"

    usage = memory.lesson_usage(base=base, root=root, hits_path=hits_log, stale_days=90, today="2026-11-30")
    old_u = next(u for u in usage if "legacy threshold" in u["text"])
    new_u = next(u for u in usage if "Kupffer" in u["text"])
    assert old_u["stale"] is True and old_u["unused_days"] >= 300
    assert new_u["stale"] is False

    # Propose prune -> goes to learn/inbox/lessons.yaml without touching LESSONS.md
    before_md = (root / "LESSONS.md").read_text(encoding="utf-8")
    props = memory.propose_prune_lessons(base=base, stale_days=90, root=root, hits_path=hits_log, today="2026-11-30")
    assert len(props) == 1 and props[0]["action"] == "prune"
    assert (root / "LESSONS.md").read_text(encoding="utf-8") == before_md

    # Reject keeps LESSONS.md intact and does not pollute seen.json
    assert learn.reject("lesson", props[0]["id"], reason="keep for reference", root=root) == "rejected"
    assert (root / "LESSONS.md").read_text(encoding="utf-8") == before_md
    assert not (root / "learn" / "seen.json").exists()

    # Citing an old lesson makes it active
    memory.cite_lesson(old_u["id"], project="liver_ir", hits_path=hits_log)
    usage_after = memory.lesson_usage(base=base, root=root, hits_path=hits_log, stale_days=90, today="2026-11-30")
    assert next(u for u in usage_after if u["id"] == old_u["id"])["stale"] is False

    # Now test accept on a fresh stale proposal removes exact line and logs pruned_line
    (root / "learn" / "review_log.jsonl").unlink(missing_ok=True)
    hits_log.unlink()
    props2 = memory.propose_prune_lessons(base=base, stale_days=90, root=root, hits_path=hits_log, today="2026-11-30")
    assert len(props2) == 1
    assert learn.accept("lesson", props2[0]["id"], root=root) == "LESSONS.md"
    after_md = (root / "LESSONS.md").read_text(encoding="utf-8")
    assert "legacy threshold" not in after_md and "Kupffer" in after_md
    log_entry = json.loads((root / "learn" / "review_log.jsonl").read_text(encoding="utf-8").splitlines()[-1])
    assert "legacy threshold" in log_entry["pruned_line"]


def test_notebook_memory_endpoints_and_cli(tmp_path, monkeypatch, capsys):
    root, base = _seed_workspace(tmp_path)
    db = tmp_path / "cli_mem.sqlite"
    hits = tmp_path / "cli_hits.jsonl"
    monkeypatch.setenv("BIOFLOW_MEMORY_DB", str(db))
    monkeypatch.setenv("BIOFLOW_LESSON_HITS", str(hits))

    from bioflow.cli import main
    main(["memory", "index", "--base", str(base), "--json"])
    idx = json.loads(capsys.readouterr().out)
    assert idx["n_chunks"] > 5

    main(["memory", "ask", "qc_mad_filtering", "--base", str(base), "--json"])
    hits_out = json.loads(capsys.readouterr().out)
    assert hits_out

    main(["memory", "card", "qc_mad_filtering", "--base", str(base), "--json"])
    card_out = json.loads(capsys.readouterr().out)
    assert card_out["n_projects"] == 2

    main(["memory", "lessons", "--days", "90", "--json"])
    assert json.loads(capsys.readouterr().out)

    main(["memory", "status", "--json"])
    assert json.loads(capsys.readouterr().out)["exists"] is True

    # HTTP server endpoints
    srv = ThreadingHTTPServer(("127.0.0.1", 0), notebook_server.make_handler(base))
    port = srv.server_address[1]
    t = threading.Thread(target=srv.serve_forever, daemon=True)
    t.start()
    try:
        r1 = json.loads(urlopen(f"http://127.0.0.1:{port}/api/memory/search?q=Kupffer").read().decode("utf-8"))
        assert r1["hits"]
        r2 = json.loads(urlopen(f"http://127.0.0.1:{port}/api/memory/card?id=qc_mad_filtering").read().decode("utf-8"))
        assert r2["n_projects"] == 2
        r3 = json.loads(urlopen(f"http://127.0.0.1:{port}/api/memory/lessons?days=90").read().decode("utf-8"))
        assert isinstance(r3["lessons"], list)
        req = Request(f"http://127.0.0.1:{port}/api/memory/index", data=b"{}",
                      headers={"Content-Type": "application/json"}, method="POST")
        r4 = json.loads(urlopen(req).read().decode("utf-8"))
        assert r4["ok"] is True
    finally:
        srv.shutdown()
        srv.server_close()


def test_memory_staleness_line_accuracy_concurrency_and_api_validation(tmp_path, monkeypatch):
    import os
    from concurrent.futures import ThreadPoolExecutor
    from urllib.error import HTTPError
    import pytest
    import yaml

    root = tmp_path / "repo"
    (root / "methods" / "custom_card").mkdir(parents=True)
    (root / "methods" / "custom_card" / "card.yaml").write_text("id: custom_card\n", encoding="utf-8")
    (root / "LESSONS.md").write_text(
        "# Lessons\n\n- [2025-01-01 · test] Initial lesson text for custom_card. Why: test. Applies to: custom_card.\n",
        encoding="utf-8",
    )

    base1 = tmp_path / "b1"
    base2 = tmp_path / "b2"
    prog1 = base1 / "progA"
    sub1 = prog1 / "topics" / "sub1"
    for p in (prog1, sub1, base2 / "other"):
        p.mkdir(parents=True, exist_ok=True)
        nb.init_notebook(p)

    # Shared program files + topic files
    (prog1 / "datasets.yaml").write_text("datasets:\n  - id: GSE99_sc\n    title: Liver atlas\n", encoding="utf-8")
    (prog1 / "literature").mkdir(exist_ok=True)
    (prog1 / "literature" / "library.json").write_text(
        json.dumps({
            "alpha": {"key": "alpha", "title": "First paper", "year": 2024},
            "beta": {"key": "beta", "title": "Second paper spatialLiverTarget", "year": 2025},
        }, indent=2),
        encoding="utf-8",
    )
    # plan.yaml puts signature_from BEFORE - id: GSE99_sc
    (sub1 / "plan.yaml").write_text(
        "topic: sub1\nstatus: approved\napproved_at: '2025-01-02'\ndatasets:\n  - id: GSE1_sp\n    signature_from: GSE99_sc\n"
        "  - id: GSE99_sc\n    modality: scRNA-seq\n    steps:\n      - step: qc\n        card: custom_card\n",
        encoding="utf-8",
    )
    rdir = sub1 / "results" / "runs" / "run_001"
    rdir.mkdir(parents=True, exist_ok=True)
    (rdir / "steps.jsonl").write_text(
        json.dumps({"id": "s001", "dataset": "GSE99_sc", "card": "custom_card", "slot": "01_qc",
                    "status": "failed", "ended": "2026-01-10T10:00:00", "note": "oom"}) + "\n",
        encoding="utf-8",
    )
    (rdir / "reflection.json").write_text(
        json.dumps({
            "run_id": "run_001",
            "time": "2026-01-10T10:05:00",
            "entries": [
                {"id": "GSE99_sc:first", "cause_key": "first", "issue": "minor", "cause": "a", "action": "b"},
                {"id": "GSE99_sc:second_refl", "cause_key": "second_refl", "issue": "uniqueReflNeedle",
                 "cause": "c", "action": "d", "card": "custom_card", "source": {"date": "2025-01-05"}},
            ],
        }, indent=2),
        encoding="utf-8",
    )
    # Old recorded date, even if file mtime is today!
    (sub1 / "decisions.yaml").write_text(
        yaml.safe_dump([{"key": "GSE99_sc:d1", "level": "auto", "status": "resolved",
                         "title": "Old custom_card note", "time": "2025-01-15T12:00:00"}], sort_keys=False),
        encoding="utf-8",
    )
    (base2 / "other" / "todo.md").write_text("- [ ] baseTwoNeedle @2026-10-01\n", encoding="utf-8")

    db = tmp_path / "mem.sqlite"
    memory.build_index(base=base1, root=root, db_path=db)

    # Exact line numbers in plan.yaml, library.json, reflection.json
    plan_hits = [h for h in memory.search("GSE99_sc", kind="plan", db_path=db, base=base1, root=root,
                                         log_lesson_hits=False) if h["entity_id"] == "GSE99_sc"]
    assert plan_hits and plan_hits[0]["source_line"] == 7  # "- id: GSE99_sc", NOT line 6 "signature_from: GSE99_sc"
    lib_hits = memory.search("spatialLiverTarget", kind="literature", db_path=db, base=base1, root=root, log_lesson_hits=False)
    assert lib_hits and lib_hits[0]["source_line"] > 1
    ref_hits = memory.search("uniqueReflNeedle", kind="reflection", db_path=db, base=base1, root=root, log_lesson_hits=False)
    assert ref_hits and ref_hits[0]["source_line"] > 5

    # steps.jsonl failed history preserved
    prof = memory.card_profile("custom_card", db_path=db, base=base1, root=root)
    assert prof["n_failures"] >= 1

    # Auto-rebuild on source edit AND on --base switch
    (root / "LESSONS.md").write_text(
        (root / "LESSONS.md").read_text(encoding="utf-8") + "\n- [2026-10-10 · newcard · test] freshLessonNeedle\n",
        encoding="utf-8",
    )
    assert memory.search("freshLessonNeedle", db_path=db, base=base1, root=root, log_lesson_hits=False)
    assert memory.search("baseTwoNeedle", db_path=db, base=base2, root=root, log_lesson_hits=False)

    # lesson_usage uses recorded dates (2025-01-15) even though mtime is today -> stale in 2026-11-30
    usage = memory.lesson_usage(base=base1, root=root, hits_path=tmp_path / "nohits.jsonl",
                                stale_days=90, today="2026-11-30")
    assert usage[0]["last_used"] == "2025-01-15" and usage[0]["stale"] is True

    # Concurrent builds + PermissionError on os.replace fallback cleanly
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(memory.build_index, base=base1, root=root, db_path=db) for _ in range(4)]
        for f in futs:
            assert f.result()["n_chunks"] > 0

    real_replace = os.replace
    monkeypatch.setattr(os, "replace", lambda s, d: (_ for _ in ()).throw(PermissionError("locked")))
    try:
        res_locked = memory.build_index(base=base1, root=root, db_path=db)
        assert res_locked["n_chunks"] > 0
    finally:
        monkeypatch.setattr(os, "replace", real_replace)

    # HTTP invalid param -> 400
    srv = ThreadingHTTPServer(("127.0.0.1", 0), notebook_server.make_handler(base1))
    port = srv.server_address[1]
    t = threading.Thread(target=srv.serve_forever, daemon=True)
    t.start()
    try:
        for bad_url in (
            f"http://127.0.0.1:{port}/api/memory/search?q=x&limit=abc",
            f"http://127.0.0.1:{port}/api/memory/card",
            f"http://127.0.0.1:{port}/api/memory/lessons?days=-5",
        ):
            with pytest.raises(HTTPError) as ei:
                urlopen(bad_url)
            assert ei.value.code == 400
    finally:
        srv.shutdown()
        srv.server_close()


def test_incremental_index_skips_unchanged_scopes_and_handles_deletions(tmp_path, monkeypatch):
    root, base = _seed_workspace(tmp_path)
    db = tmp_path / "inc_mem.sqlite"

    # build_index must never call slow nb.summarize()
    monkeypatch.setattr(nb, "summarize", lambda *a, **kw: (_ for _ in ()).throw(AssertionError("nb.summarize called!")))

    info1 = memory.build_index(base=base, root=root, db_path=db)
    assert info1["incremental"] is False and info1["n_chunks"] > 10

    calls = {"repo": 0, "topic": []}
    orig_repo = memory._collect_repo_chunks
    orig_topic = memory._collect_topic_only

    def spy_repo(r):
        calls["repo"] += 1
        return orig_repo(r)

    def spy_topic(proj, b):
        calls["topic"].append(proj.name)
        return orig_topic(proj, b)

    monkeypatch.setattr(memory, "_collect_repo_chunks", spy_repo)
    monkeypatch.setattr(memory, "_collect_topic_only", spy_topic)

    # No file edits -> 0 collectors invoked
    info2 = memory.build_index(base=base, root=root, db_path=db)
    assert info2["incremental"] is True and info2["updated_scopes"] == []
    assert calls["repo"] == 0 and calls["topic"] == []

    # Edit only liver_ir -> only liver_ir re-collected (not colon_dss, not __repo__)
    (base / "liver_ir" / "todo.md").write_text(
        "- [ ] Check Kupffer markers  @2026-11-29  !\n- [ ] UniqueIncrementalTodoNeedle  @2026-12-03\n",
        encoding="utf-8",
    )
    info3 = memory.build_index(base=base, root=root, db_path=db)
    assert info3["incremental"] is True
    assert info3["updated_scopes"] == ["proj:liver_ir"]
    assert calls["repo"] == 0 and calls["topic"] == ["liver_ir"]
    assert memory.search("UniqueIncrementalTodoNeedle", db_path=db, base=base, root=root, log_lesson_hits=False)

    # Delete colon_dss -> its chunks vanish from both chunks and FTS
    shutil.rmtree(base / "colon_dss")
    info4 = memory.build_index(base=base, root=root, db_path=db)
    assert "proj:colon_dss" in info4["updated_scopes"]
    assert not memory.search("GSE2_scRNA", db_path=db, base=base, root=root, log_lesson_hits=False)


def test_brief_repo_only_and_project_scope(tmp_path, monkeypatch):
    root, base = _seed_workspace(tmp_path)
    db = tmp_path / "scoped_mem.sqlite"
    hits_log = tmp_path / "scoped_hits.jsonl"

    # Seed an extra needle in colon_dss so we can prove project="liver_ir" excludes it
    (base / "colon_dss" / "todo.md").write_text("- [ ] ColonOnlyBriefNeedle @2026-12-01\n", encoding="utf-8")

    topic_calls: list[str] = []
    orig_topic = memory._collect_topic_only

    def spy_topic(proj, b):
        topic_calls.append(proj.name)
        return orig_topic(proj, b)

    monkeypatch.setattr(memory, "_collect_topic_only", spy_topic)

    # repo_only skips project folders completely while finding LESSONS.md
    b_repo = memory.brief("Kupffer", repo_only=True, db_path=db, base=base, root=root,
                          log_lesson_hits=False, hits_path=hits_log)
    assert "LESSONS.md:4" in b_repo
    assert topic_calls == []

    # project="liver_ir" returns both repo LESSONS.md AND liver_ir entries without scanning colon_dss
    b_proj = memory.brief("Kupffer", project="liver_ir", db_path=db, base=base, root=root,
                          log_lesson_hits=False, hits_path=hits_log)
    assert "LESSONS.md:4" in b_proj
    assert "liver_ir/" in b_proj
    assert topic_calls == ["liver_ir"]
    assert "ColonOnlyBriefNeedle" not in memory.brief(
        "ColonOnlyBriefNeedle", project="liver_ir", db_path=db, base=base, root=root,
        log_lesson_hits=False, hits_path=hits_log,
    )
