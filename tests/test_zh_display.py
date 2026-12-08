"""Tests for the Chinese notebook display layer (bioflow/i18n.py) and sidecar files."""
from __future__ import annotations

import json
import threading
import urllib.error
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest
import yaml

from bioflow import bench, cli, i18n, knowledge, memory, methods as M, notebook as nb, notebook_server
from bioflow.project import ROOT


def _walk_values(obj):
    if isinstance(obj, str):
        yield obj
    elif isinstance(obj, list):
        for x in obj:
            yield from _walk_values(x)
    elif isinstance(obj, dict):
        for v in obj.values():
            yield from _walk_values(v)


def test_every_card_zh_yaml_is_valid_and_complete():
    cards = M.load_cards()
    assert len(cards) >= 52
    for c in cards:
        fp = Path(c["_dir"]) / "card.zh.yaml"
        assert fp.is_file(), f"missing {fp}"
        zh = yaml.safe_load(fp.read_text(encoding="utf-8"))
        assert isinstance(zh, dict), c["id"]
        assert str(zh.get("source_hash") or "").strip(), f"{c['id']}: missing source_hash"
        assert str(zh.get("title") or "").strip(), f"{c['id']}: missing title"
        en_pits = c.get("pitfalls") or []
        zh_pits = zh.get("pitfalls") or []
        assert len(zh_pits) == len(en_pits), f"{c['id']}: pitfalls count {len(zh_pits)} != {len(en_pits)}"
        declared = {str(b.get("case")) for b in (c.get("benchmark") or []) if b.get("case")}
        bm_zh = zh.get("benchmark") or {}
        assert isinstance(bm_zh, dict), c["id"]
        assert set(bm_zh).issubset(declared), f"{c['id']}: unknown benchmark keys {set(bm_zh) - declared}"
        for val in _walk_values(zh):
            assert "TODO:" not in val, f"{c['id']}: leftover TODO in {val!r}"


def test_lessons_zh_yaml_covers_all_lessons():
    fp = ROOT / "LESSONS.zh.yaml"
    assert fp.is_file()
    raw = yaml.safe_load(fp.read_text(encoding="utf-8"))
    assert isinstance(raw, dict)
    assert str(raw.get("header") or "").strip()
    items = raw.get("items") or []
    assert items
    for it in items:
        assert str(it.get("hash") or "").strip()
        assert "TODO:" not in str(it.get("zh") or "")

    bullets = [
        ln.strip()
        for ln in (ROOT / "LESSONS.md").read_text(encoding="utf-8").splitlines()
        if ln.lstrip().startswith("- [")
    ]
    by_hash = {it["hash"]: it["zh"] for it in items}
    for b in bullets:
        h = i18n.lesson_hash(b)
        assert h in by_hash, f"missing LESSONS.zh.yaml entry for {b}"
    localized = i18n.localize_lessons_md((ROOT / "LESSONS.md").read_text(encoding="utf-8"))
    assert "（未翻译）" not in localized
    assert "经验教训" in localized


def test_zh_glossary_covers_all_metrics_slots_statuses_and_tiers():
    g = i18n.glossary()
    metrics = {k for c in M.load_cards() for b in (c.get("benchmark") or []) for k in (b.get("pass") or {})}
    missing_metrics = sorted(metrics - set(g["metrics"]))
    missing_slots = sorted(set(M.SLOTS) - set(g["slots"]))
    missing_statuses = sorted(set(M.STATUSES) - set(g["statuses"]))
    missing_tiers = sorted(set(bench.TIERS) - set(g["tiers"]))
    missing_grades = sorted({"pass", "fail", "partial", "untested"} - set(g["grades"]))
    assert not missing_metrics, f"missing metrics in zh_glossary.yaml: {missing_metrics}"
    assert not missing_slots, f"missing slots in zh_glossary.yaml: {missing_slots}"
    assert not missing_statuses, f"missing statuses in zh_glossary.yaml: {missing_statuses}"
    assert not missing_tiers, f"missing tiers in zh_glossary.yaml: {missing_tiers}"
    assert not missing_grades, f"missing grades in zh_glossary.yaml: {missing_grades}"


def test_agent_facing_card_and_memory_ignore_chinese_sidecars():
    for cid in ("bulk_deseq2", "banksy_spatial_domains", "pseudobulk_deseq2"):
        c = M.get(cid)
        for bad_key in ("zh_state", "en", "summary_zh", "preview_caption", "params_zh", "source_hash"):
            assert bad_key not in c
    chunks = memory._collect_repo_chunks(ROOT)
    sources = {ch["source_file"] for ch in chunks}
    assert "LESSONS.md" in sources
    assert "LESSONS.zh.yaml" not in sources
    assert not any(s.endswith("card.zh.yaml") or s.endswith("zh_glossary.yaml") for s in sources)


def test_localize_card_states_and_idempotence(tmp_path):
    cdir = tmp_path / "fake_card"
    cdir.mkdir()
    card = {
        "id": "fake_card",
        "_dir": cdir,
        "title": "English Title",
        "when_to_use": "Use when X.",
        "when_not_to_use": "Never when Y.",
        "pitfalls": ["Pitfall one.", "Pitfall two."],
        "benchmark": [{"case": "toy_1", "tier": "toy", "why": "Checks signal.", "pass": {"accuracy": ">= 0.9"}}],
    }
    base_d = {
        "id": "fake_card",
        "title": card["title"],
        "when_to_use": card["when_to_use"],
        "when_not_to_use": card["when_not_to_use"],
        "pitfalls": list(card["pitfalls"]),
    }

    # 1. Missing sidecar
    missing_d = i18n.localize_card(base_d, card)
    assert missing_d["zh_state"] == "missing"
    assert missing_d["title"] == "English Title"
    assert missing_d["en"]["title"] == "English Title"

    # 2. Stale sidecar (mismatched source_hash)
    (cdir / "card.zh.yaml").write_text(
        yaml.safe_dump({
            "source_hash": "000000000000",
            "title": "中文标题",
            "when_to_use": "当 X 时使用。",
            "when_not_to_use": "绝不在 Y 时使用。",
            "pitfalls": ["注意事项一。", "注意事项二。"],
        }, allow_unicode=True),
        encoding="utf-8",
    )
    stale_d = i18n.localize_card(base_d, card)
    assert stale_d["zh_state"] == "stale"
    assert stale_d["title"] == "中文标题"
    assert stale_d["en"]["title"] == "English Title"

    # 3. Matching hash -> ok, and idempotent on second localize_card call
    (cdir / "card.zh.yaml").write_text(
        yaml.safe_dump({
            "source_hash": i18n.source_hash(card),
            "title": "中文标题",
            "summary": "一句话中文摘要",
            "when_to_use": "当 X 时使用。",
            "when_not_to_use": "绝不在 Y 时使用。",
            "pitfalls": ["注意事项一。", "注意事项二。"],
            "benchmark": {"toy_1": "检查预埋信号。"},
            "preview_caption": "左图；右图。",
            "params": {"alpha": "显著性阈值"},
        }, allow_unicode=True),
        encoding="utf-8",
    )
    ok_d = i18n.localize_card(base_d, card)
    assert ok_d["zh_state"] == "ok"
    assert ok_d["title"] == "中文标题"
    assert ok_d["summary_zh"] == "一句话中文摘要"
    assert ok_d["preview_caption"] == "左图；右图。"
    assert ok_d["params_zh"] == {"alpha": "显著性阈值"}
    ok_d2 = i18n.localize_card(ok_d, card)
    assert ok_d2["en"]["title"] == "English Title"
    assert ok_d2["title"] == "中文标题"

    # 4. Pitfalls count mismatch forces stale and preserves remaining English
    (cdir / "card.zh.yaml").write_text(
        yaml.safe_dump({
            "source_hash": i18n.source_hash(card),
            "title": "中文标题",
            "when_to_use": "当 X 时使用。",
            "when_not_to_use": "绝不在 Y 时使用。",
            "pitfalls": ["注意事项一。"],
        }, allow_unicode=True),
        encoding="utf-8",
    )
    mismatch_d = i18n.localize_card(base_d, card)
    assert mismatch_d["zh_state"] == "stale"
    assert mismatch_d["pitfalls"] == ["注意事项一。", "Pitfall two."]


def test_localize_bench_and_lessons_and_stubs(tmp_path):
    cdir = tmp_path / "fake_card"
    cdir.mkdir()
    card = {
        "id": "fake_card",
        "_dir": cdir,
        "title": "Fake",
        "when_to_use": "Use X",
        "when_not_to_use": "Not Y",
        "pitfalls": ["P1"],
        "benchmark": [{"case": "c1", "tier": "toy", "why": "English reason", "pass": {"accuracy": ">= 0.9"}}],
    }
    p = i18n.stub(card)
    assert p.name == "card.zh.yaml"
    stub_data = yaml.safe_load(p.read_text(encoding="utf-8"))
    assert stub_data["title"].startswith("TODO: ")
    assert stub_data["benchmark"]["c1"].startswith("TODO: ")

    # Translate title & benchmark, re-run stub -> kept while untranslated stays TODO
    stub_data["title"] = "假卡"
    stub_data["benchmark"]["c1"] = "中文说明"
    p.write_text(yaml.safe_dump(stub_data, allow_unicode=True, sort_keys=False), encoding="utf-8")
    i18n.stub(card)
    after = yaml.safe_load(p.read_text(encoding="utf-8"))
    assert after["title"] == "假卡" and after["benchmark"]["c1"] == "中文说明"
    assert after["when_to_use"].startswith("TODO: ")

    detail = {
        "grade": "pass",
        "card": "fake_card",
        "cases": [{"case": "c1", "tier": "toy", "why": "English reason", "pass": {"accuracy": ">= 0.9"},
                   "metrics": {"accuracy": {"value": 0.95, "rule": ">= 0.9", "ok": True}}, "ok": True, "date": "", "error": ""}],
        "history": [],
    }
    loc_b = i18n.localize_bench(detail, card)
    assert loc_b["grade_zh"] == "通过"
    c0 = loc_b["cases"][0]
    assert c0["tier"] == "toy" and c0["tier_zh"] == "预埋信号"
    assert c0["why"] == "中文说明" and c0["why_en"] == "English reason"
    assert c0["metrics"]["accuracy"]["label_zh"] == "准确率"
    assert c0["pass_labels"]["accuracy"] == "准确率"

    # Lessons stub and localization on tmp_path
    lroot = tmp_path / "lrepo"
    lroot.mkdir()
    b1 = "- [2026-12-01 · p1] Keep seeds fixed. Why: reproducibility. Applies to: all."
    b2 = "- [2026-12-02 · p2] Untranslated bullet."
    (lroot / "LESSONS.md").write_text(f"# Lessons\n\nIntro\n\n{b1}\n{b2}\n", encoding="utf-8")
    lzh_path, added = i18n.lessons_stub(root=lroot)
    assert added == 2
    ldata = yaml.safe_load(lzh_path.read_text(encoding="utf-8"))
    ldata["items"][0]["zh"] = "[2026-12-01 · p1] 保持随机种子固定。原因：可复现性。"
    lzh_path.write_text(yaml.safe_dump(ldata, allow_unicode=True, sort_keys=False), encoding="utf-8")
    md_out = i18n.localize_lessons_md((lroot / "LESSONS.md").read_text(encoding="utf-8"), root=lroot)
    assert "保持随机种子固定" in md_out
    assert f"{b2}（未翻译）" in md_out
    assert i18n.lesson_text_zh(b1, root=lroot) == "保持随机种子固定。原因：可复现性。"
    assert i18n.lesson_text_zh(b2, root=lroot) == ""


def test_notebook_endpoints_and_cli_zh_status(tmp_path, capsys):
    proj = tmp_path / "p"
    proj.mkdir()
    (proj / "project.json").write_text(json.dumps({"topic": "Test", "status": "analysis"}), encoding="utf-8")
    nb.init_notebook(proj, [{"id": "GSE1", "modality": "bulk", "role": "主数据集", "status": "downloaded"}])

    srv = ThreadingHTTPServer(("127.0.0.1", 0), notebook_server.make_handler(tmp_path))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    url = f"http://127.0.0.1:{srv.server_address[1]}"
    try:
        kb = json.load(urllib.request.urlopen(url + "/api/kb"))
        assert kb["slots_zh"]["04_differential"]
        assert kb["glossary"]["metrics"]["planted_recall"]
        assert "经验教训" in kb["lessons_zh"] and "Lessons" in kb["lessons"]
        deseq_sum = next(c for c in kb["cards"] if c["id"] == "bulk_deseq2")
        assert deseq_sum["zh_state"] == "ok" and deseq_sum["has_preview"] is True
        assert deseq_sum["en"]["title"] != deseq_sum["title"]

        m = json.load(urllib.request.urlopen(url + "/api/method?id=bulk_deseq2"))
        assert m["zh_state"] == "ok" and m["has_preview"] is True
        assert m["preview_caption"] and m["summary_zh"] and m["params_zh"]["treated"]
        assert m["en"]["title"] == "Bulk RNA-seq differential expression with PyDESeq2"
        assert m["benchmark"]["cases"][0]["why_en"] != m["benchmark"]["cases"][0]["why"]
        assert m["benchmark"]["cases"][0]["tier_zh"]

        with urllib.request.urlopen(url + "/api/method/preview?id=bulk_deseq2") as resp:
            assert resp.status == 200
            assert resp.headers["Content-Type"] == "image/png"
            assert resp.headers["X-Content-Type-Options"] == "nosniff"
            assert resp.read(8).startswith(b"\x89PNG")

        with pytest.raises(urllib.error.HTTPError) as exc:
            urllib.request.urlopen(url + "/api/method/preview?id=no_such_card")
        assert exc.value.code == 404

        with pytest.raises(urllib.error.HTTPError) as exc2:
            urllib.request.urlopen(url + "/api/method/preview?id=pseudobulk_deseq2")
        assert exc2.value.code == 404

        ml = json.load(urllib.request.urlopen(url + "/api/memory/lessons"))
        assert ml["lessons"] and all(x.get("text_zh") for x in ml["lessons"])
    finally:
        srv.shutdown()

    cli.main(["zh", "status"])
    out = capsys.readouterr().out
    n = len(M.load_cards())
    assert f"cards: {n}/{n} ok" in out and "lessons: 9/9 ok" in out
