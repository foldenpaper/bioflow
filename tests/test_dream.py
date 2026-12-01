"""Weekly memory review (dream), lesson provenance fields, supersede and retirement."""
import json

from bioflow import cli, decisions, dream, learn, memory
from bioflow import notebook as nb

from test_memory import _seed_workspace


def _override(proj, ds):
    opts = [{"id": "auto", "label": "auto cap"}, {"id": "fixed", "label": "fixed 8%"}]
    decisions.record(proj, f"{ds}:qc:mt_cap", "notify", "mt cap", options=opts, recommended="fixed")
    decisions.resolve(proj, f"{ds}:qc:mt_cap", "auto", by="user")


def test_lesson_fields_accept_writes_source_and_verified(tmp_path):
    root, _ = _seed_workspace(tmp_path)
    x = learn.propose_lesson("Use per-sample tests for composition", "pooled cells inflate n", "composition step",
                             "doi:10.1/x", "agent", lid="comp", root=root)
    assert learn.accept("lesson", x["id"], root=root) == "LESSONS.md"
    new = next(ls for ls in memory.parse_lessons(root) if ls["text"].startswith("Use per-sample"))
    assert new["source"] == "doi:10.1/x" and new["why"] == "pooled cells inflate n"
    assert new["applies_to"] == "composition step" and new["verified"]
    old = next(ls for ls in memory.parse_lessons(root) if "Kupffer" in ls["text"])
    assert old["source"] == "" and old["verified"] == "" and old["applies_to"] == "qc_mad_filtering"


def test_supersede_replaces_in_place_and_archives(tmp_path):
    root, base = _seed_workspace(tmp_path)
    old = next(ls for ls in memory.parse_lessons(root) if "Kupffer" in ls["text"])
    x = learn.propose_lesson("Kupffer-rich samples use the data-driven mt cap", "fixed caps drop real cells",
                             "qc_mad_filtering", "run r_001", "agent", lid="kc_auto", supersedes=old["id"], root=root)
    assert x["action"] == "supersede" and x["lesson_line"] == old["raw"].strip()
    before = (root / "LESSONS.md").read_text(encoding="utf-8")
    assert old["raw"].strip() in before  # proposing changes nothing
    learn.accept("lesson", "kc_auto", root=root)
    lines = (root / "LESSONS.md").read_text(encoding="utf-8").splitlines()
    assert not any("固定 8%" in l for l in lines)
    assert lines[old["line"] - 1].startswith("- [") and "data-driven mt cap" in lines[old["line"] - 1]
    retired = (root / "learn" / "retired_lessons.md").read_text(encoding="utf-8")
    assert "retired: superseded; replaced by: Kupffer-rich" in retired and "固定 8%" in retired
    hits = memory.search("固定", db_path=tmp_path / "m.sqlite", base=base, root=root, log_lesson_hits=False)
    assert any(h["kind"] == "retired_lesson" and h["source_file"] == "learn/retired_lessons.md" for h in hits)


def test_prune_accept_archives_instead_of_deleting(tmp_path):
    root, base = _seed_workspace(tmp_path)
    props = memory.propose_prune_lessons(base=base, root=root, hits_path=tmp_path / "h.jsonl", today="2026-11-30")
    learn.accept("lesson", props[0]["id"], root=root)
    assert "legacy threshold" not in (root / "LESSONS.md").read_text(encoding="utf-8")
    assert "legacy threshold" in (root / "learn" / "retired_lessons.md").read_text(encoding="utf-8")


def test_dream_queues_proposals_reports_and_never_edits_lessons(tmp_path):
    root, base = _seed_workspace(tmp_path)
    topics = nb.all_topics(base)
    assert len(topics) >= 2
    for t in topics[:2]:
        _override(t, "GSEX")
    priv = tmp_path / "claude_mem"
    priv.mkdir()
    (priv / "qc.md").write_text("---\nname: qc\ndescription: mt threshold for liver\n---\nUse auto mt cap in qc_mad_filtering\n",
                                encoding="utf-8")
    (priv / "style.md").write_text("---\nname: style\ndescription: reply in Chinese\n---\nAnswer first.\n", encoding="utf-8")
    before = (root / "LESSONS.md").read_text(encoding="utf-8")

    r = dream.dream(base=base, root=root, today="2026-11-30", private_dirs=[priv], hits_path=tmp_path / "h.jsonl")
    assert (root / "LESSONS.md").read_text(encoding="utf-8") == before
    ids = {p["id"] for p in r["proposals"]}
    assert "override_qc_mt_cap_auto" in ids
    assert any(p["action"] == "prune" for p in r["proposals"])
    assert r["overrides"][0]["class"] == "qc:mt_cap" and len(r["overrides"][0]["where"]) == 2
    assert [p["path"] for p in r["private_notes"]] == [str(priv / "qc.md")]
    assert r["lessons"]["n"] == 2 and len(r["lessons"]["no_source"]) == 2
    md = (root / "learn" / "dreams" / "2026-11-30.md").read_text(encoding="utf-8")
    assert "override_qc_mt_cap_auto" in md and "qc.md" in md
    assert json.loads((root / "learn" / "state.json").read_text(encoding="utf-8"))["last_dream"] == "2026-11-30"
    # the literature watch's digests stay untouched (learn.inbox reads the newest digest json)
    assert not list((root / "learn").glob("digests/*.json"))

    r2 = dream.dream(base=base, root=root, today="2026-11-30", private_dirs=[priv], hits_path=tmp_path / "h.jsonl")
    assert r2["proposals"] == []  # nothing queued twice
    pending = {x["id"] for x in learn.inbox(root)["lessons"]}
    assert "override_qc_mt_cap_auto" in pending


def test_memory_brief_dream_and_propose_lesson_cli(tmp_path, monkeypatch, capsys):
    root, base = _seed_workspace(tmp_path)
    monkeypatch.setenv("BIOFLOW_MEMORY_DB", str(tmp_path / "cli.sqlite"))
    monkeypatch.setenv("BIOFLOW_LESSON_HITS", str(tmp_path / "hits.jsonl"))
    orig_dream, orig_prop, orig_brief = dream.dream, learn.propose_lesson, memory.brief
    monkeypatch.setattr(dream, "dream", lambda **kw: orig_dream(root=root, **kw))
    monkeypatch.setattr(learn, "propose_lesson", lambda *a, **kw: orig_prop(*a, root=root, **kw))
    monkeypatch.setattr(memory, "brief", lambda q, **kw: orig_brief(q, root=root, **kw))

    cli.main(["memory", "brief", "Kupffer", "--base", str(base)])
    assert "LESSONS.md:" in capsys.readouterr().out

    cli.main(["memory", "dream", "--base", str(base), "--private", str(tmp_path / "none"), "--no-propose"])
    out = capsys.readouterr().out
    assert out.startswith("# Memory review") and "Lesson health" in out
    assert (root / "learn" / "dreams").is_dir()

    old = next(ls for ls in memory.parse_lessons(root) if "legacy" in ls["text"])
    cli.main(["learn", "propose-lesson", "New threshold rule", "--why", "benchmark", "--applies-to", "legacy_tool",
              "--source", "run r_001", "--found-by", "agent", "--id", "newrule", "--supersedes", old["id"]])
    assert "replaces an existing lesson" in capsys.readouterr().out
