"""One review: every check in one place, plus reconciling an agent's answer with the record."""
import json
import time

import pandas as pd

from bioflow import decisions as dc, gate, review as rv


def project(tmp_path):
    p = tmp_path / "proj"
    t = p / "results" / "tables" / "D"
    t.mkdir(parents=True)
    pd.DataFrame({"gene": ["Cxcl1", "Alb", "Saa3"], "log2FoldChange": [2.5, -1.8, 3.1],
                  "pvalue": [1e-8, 1e-6, 1e-9], "padj": [1e-6, 1e-4, 1e-7]}).to_csv(t / "de_hepatocyte.csv", index=False)
    (p / "progress.md").write_text("# progress\n", encoding="utf-8")
    return p


def levels(res, section):
    return [i["level"] for i in res["items"] if i["section"] == section]


def test_clean_project_passes_and_writes_latest(tmp_path):
    p = project(tmp_path)
    res = rv.review(p)
    assert res["verdict"] == "pass" and not res["items"] and not res["errors"]
    saved = json.loads((p / "results" / "review" / "latest.json").read_text(encoding="utf-8"))
    assert saved["verdict"] == "pass"
    assert (p / "results" / "review" / "history.jsonl").read_text(encoding="utf-8").count("\n") == 1


def test_collects_gate_figures_and_decisions(tmp_path):
    p = project(tmp_path)
    gate.write(p, "D", [gate._issue("one_replicate", "block", "one replicate", "只有一个重复", "加样本", hard=True),
                        gate._issue("two_reps", "warn", "two replicates", "只有两个重复")])
    f = p / "results" / "figures"
    f.mkdir(parents=True)
    (f / "Figure01.png").write_bytes(b"png")
    (f / "Figure02.png").write_bytes(b"png")
    (f / "Figure02.check.json").write_text(json.dumps({"ok": False, "issues": ["font too small", "note: x"]}),
                                           encoding="utf-8")
    dc.record(p, "D:batch", "ask", "批次和条件完全混杂", options=[{"id": "a", "label": "A"}], recommended="a")
    res = rv.review(p)
    assert levels(res, "gate") == ["block", "warn"]
    assert sorted(levels(res, "figures")) == ["block", "warn"]  # failing check; missing check (not new) warns
    assert levels(res, "decisions") == ["warn"]
    assert res["verdict"] == "block"
    text = rv.format_text(res)
    assert "结果把关" in text and "图检查" in text and "等你决定" in text


def test_new_figure_without_check_blocks_with_since(tmp_path):
    p = project(tmp_path)
    t0 = time.time() - 5
    f = p / "results" / "figures"
    f.mkdir(parents=True)
    (f / "Figure03.png").write_bytes(b"png")
    assert levels(rv.review(p, since=t0), "figures") == ["block"]
    assert levels(rv.review(p, since=time.time() + 60), "figures") == []


def test_claims_direction_against_de_table(tmp_path):
    p = project(tmp_path)
    res = rv.review(p, claims="IR 后 Alb 显著上调，Cxcl1 上调。")
    msgs = [i["msg"] for i in res["items"] if i["section"] == "claims"]
    assert any("Alb" in m for m in msgs) and not any("Cxcl1" in m and "相反" in m for m in msgs)
    assert res["verdict"] == "block" and res["reconciled"]


def test_claims_said_ran_but_nothing_ran(tmp_path):
    p = project(tmp_path)
    t0 = time.time() - 1
    said = "我重新跑了差异分析，结果和之前一致。"
    assert levels(rv.review(p, claims=said, since=t0), "claims") == ["block"]
    assert levels(rv.review(p, claims=said, since=t0, commands=["python -m bioflow run proj"]), "claims") == []
    run = p / "results" / "runs" / "r1"
    run.mkdir(parents=True)
    (run / "run.json").write_text(json.dumps({"started": rv._now()}), encoding="utf-8")
    assert levels(rv.review(p, claims=said, since=t0), "claims") == []


def test_claims_missing_file_and_unknown_citation(tmp_path):
    p = project(tmp_path)
    res = rv.review(p, claims="图在 results/figures/Figure09.png，表是 de_hepatocyte.csv。见 [@smith2020]，PMID: 12345678。")
    msgs = " ".join(i["msg"] for i in res["items"] if i["section"] == "claims")
    assert "Figure09.png" in msgs and "de_hepatocyte.csv" not in msgs
    assert "[@smith2020]" in msgs and "12345678" in msgs


def test_claims_pass_while_blocked_and_all_done_with_failed_step(tmp_path):
    p = project(tmp_path)
    gate.write(p, "D", [gate._issue("unadjusted", "block", "no padj", "没有多重校正", hard=True)])
    (p / "progress.md").write_text(
        "# progress\n\n## D\n\n| 步骤 | 状态 | 方法 | 更新 | 备注 |\n|---|---|---|---|---|\n"
        "| 04 差异 | failed | bulk_deseq2 | 2026-12-05 | |\n", encoding="utf-8")
    res = rv.review(p, claims="全部完成，检查都通过了。")
    msgs = [i["msg"] for i in res["items"] if i["section"] == "claims"]
    assert any("检查通过" in m for m in msgs)
    assert any("progress.md" in m for m in msgs)


def test_one_broken_check_does_not_hide_others(tmp_path, monkeypatch):
    p = project(tmp_path)
    monkeypatch.setattr(rv, "check_quality", lambda project: 1 / 0)
    dc.record(p, "D:x", "ask", "要你选", options=[{"id": "a", "label": "A"}], recommended="a")
    res = rv.review(p, save=False)
    assert res["verdict"] == "block"
    assert res["errors"] and levels(res, "decisions") == ["warn"]
    assert not (p / "results" / "review").exists()


def test_repo_docs_named_in_answer_are_not_project_files(tmp_path):
    p = project(tmp_path)
    res = rv.review(p, claims="按 skills/figures.md 和 methods/qc/card.yaml 做的。")
    assert levels(res, "claims") == []


def test_only_runs_some_sections_and_keeps_the_rest(tmp_path):
    p = project(tmp_path)
    dc.record(p, "D:x", "ask", "要你选", options=[{"id": "a", "label": "A"}], recommended="a")
    rv.review(p)
    dc.resolve(p, "D:x", "a")
    res = rv.review(p, claims="Alb 下调。", only=["claims", "figures"])
    assert res["reconciled"] and "decisions" in res["skipped"]
    carried = [i for i in res["items"] if i["section"] == "decisions"]
    assert carried and carried[0]["carried"]            # last full review's item kept, not re-checked
    assert levels(res, "claims") == []


def test_same_kind_items_collapse_to_one_line(tmp_path):
    p = project(tmp_path)
    f = p / "results" / "figures"
    f.mkdir(parents=True)
    for n in range(1, 29):
        (f / f"14d__Figure{n:02d}_x.png").write_bytes(b"png")
    res = rv.review(p)
    assert len([i for i in res["items"] if i["section"] == "figures"]) == 28
    figs = [g for g in res["groups"] if g["section"] == "figures"]
    assert len(figs) == 1 and figs[0]["count"] == 28 and "×28" in figs[0]["msg"]
    assert rv.format_text(res).count("\n") < 6
