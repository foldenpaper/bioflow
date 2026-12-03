"""Tests for fast 1-second `bioflow status` overview and project snapshot."""
import csv
import json
from pathlib import Path

from bioflow import decisions, edits, notebook as nb, status
from bioflow.cli import main


def _seed_projects(tmp_path: Path):
    base = tmp_path / "projects"
    lib_dir = base / "_library" / "yap_sets"
    lib_dir.mkdir(parents=True)
    (lib_dir / "meta.yaml").write_text(
        "id: yap_sets\ntitle: YAP signatures\nkind: gene_sets\ngenesets:\n  n_sets: 2\n  n_genes: 15\n",
        encoding="utf-8",
    )

    p1 = base / "liver_ir"
    (p1 / "results" / "tables" / "GSE1").mkdir(parents=True)
    (p1 / "results" / "figures").mkdir(parents=True)
    (p1 / "results" / "runs" / "20261203T010000Z-aaaa").mkdir(parents=True)
    (p1 / "data" / "processed").mkdir(parents=True)
    (p1 / "scripts").mkdir(parents=True)

    (p1 / "project.json").write_text(json.dumps({"topic": "Mouse liver IR injury"}), encoding="utf-8")
    (p1 / "plan.yaml").write_text("topic: Mouse liver IR injury\nstatus: approved\n", encoding="utf-8")
    nb.init_notebook(p1)
    nb.upsert_dataset(p1, "GSE1", title="Liver bulk", modality="bulk RNA-seq",
                      organism="Mus musculus", samples=12, status="analyzing")
    nb.set_step(p1, "GSE1", "01", "done", "bulk_qc_filter", "12 samples")
    (p1 / "todo.md").write_text("# Todo\n- [ ] Check YAP pathway  @2026-12-03  !\n- [x] Done item\n", encoding="utf-8")
    edits.record(p1, "待办", "- [ ] old", "- [x] new", where="todo.md")
    decisions.record(p1, "GSE1:batch", "ask", "Confirm batch design", "Batch overlaps",
                     "GSE1", "04", ["proceed", "adjust"], "proceed")

    with (p1 / "results" / "tables" / "GSE1" / "de_contrasts_summary.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["comparison", "n_treated", "n_reference", "design", "genes_tested", "n_padj_lt_005"])
        w.writeheader()
        w.writerow({"comparison": "Treat vs Ctrl", "n_treated": 6, "n_reference": 6, "design": "~ group",
                    "genes_tested": 15000, "n_padj_lt_005": 420})
    (p1 / "results" / "tables" / "GSE1" / "de_treat_vs_ctrl.csv").write_text("gene,stat\nYAP1,4.2\n", encoding="utf-8")
    (p1 / "results" / "tables" / "GSE1" / "gsea_yap_summary.csv").write_text("set,nes\nYAP,1.8\n", encoding="utf-8")

    (p1 / "results" / "figures" / "Figure01_PCA.png").write_bytes(b"png")
    (p1 / "results" / "figures" / "Figure01_PCA.check.json").write_text(
        json.dumps({"figure": "Figure01_PCA", "style_version": "1.3", "ok": True, "issues": []}),
        encoding="utf-8",
    )
    (p1 / "data" / "processed" / "counts.h5ad").write_bytes(b"0" * 1024)
    (p1 / "scripts" / "run_yap.py").write_text('"""Run YAP GSEA on bulk DE."""\nprint(1)\n', encoding="utf-8")
    (p1 / "palette_lock.json").write_text(json.dumps({"group": {"Treat": "#8C3B4A", "Ctrl": "#2B4C7E"}}), encoding="utf-8")
    (p1 / "results" / "runs" / "20261203T010000Z-aaaa" / "run.json").write_text(
        json.dumps({"id": "20261203T010000Z-aaaa", "status": "done", "started": "2026-12-03T01:00:00+00:00",
                    "runtime_min": 0.5, "env": {"accelerator": {"tpu": "v5e-1"}}}),
        encoding="utf-8",
    )

    # Sub-topic
    sub = p1 / "topics" / "yap_sub"
    sub.mkdir(parents=True)
    (sub / "project.json").write_text(json.dumps({"topic": "YAP subtopic"}), encoding="utf-8")
    nb.init_notebook(sub)
    return base, p1, sub


def test_status_overview_and_project_snapshot_are_readonly_and_complete(tmp_path, capsys):
    base, p1, _ = _seed_projects(tmp_path)

    ov = status.overview(base=base, live_colab=False)
    assert len(ov["projects"]) == 2
    p1_row = next(r for r in ov["projects"] if r["id"] == "liver_ir")
    assert p1_row["unread_edits"] == 1
    assert p1_row["todo_open"] == 1
    assert p1_row["pending_asks"] == 1
    assert p1_row["n_figures"] == 1 and p1_row["n_scripts"] == 1
    assert "liver_ir" in status.format_overview(ov)

    # Project snapshot must NOT mark edits as read
    assert not (p1 / edits.READ).exists()
    ps = status.project_status("liver_ir", base=base, live_colab=False)
    assert not (p1 / edits.READ).exists()
    assert ps["next_figure_hint"] == "Figure02"
    assert ps["unread_edits"]["count"] == 1
    assert ps["todos"]["open"] == 1 and ps["todos"]["open_items"][0]["important"] is True
    assert ps["decisions"]["pending_asks"][0]["key"] == "GSE1:batch"
    assert ps["tables"]["GSE1"]["de_contrasts_summary"][0]["comparison"] == "Treat vs Ctrl"
    assert ps["tables"]["GSE1"]["gsea_summaries"] == ["gsea_yap_summary.csv"]
    assert ps["scripts"][0]["summary"] == "Run YAP GSEA on bulk DE."
    assert ps["palette_lock"] == {"group": 2}
    assert ps["latest_run"]["id"] == "20261203T010000Z-aaaa"
    txt = status.format_project(ps)
    assert "next=Figure02" in txt and "Treat vs Ctrl" in txt

    # Sub-topic resolution & CLI entrypoint
    sub_ps = status.project_status("liver_ir/yap_sub", base=base, live_colab=False)
    assert sub_ps["id"] == "liver_ir/yap_sub"

    main(["status", "--base", str(base), "--json"])
    cli_ov = json.loads(capsys.readouterr().out)
    assert len(cli_ov["projects"]) == 2

    main(["status", "liver_ir", "--base", str(base)])
    cli_txt = capsys.readouterr().out
    assert "Project: liver_ir" in cli_txt and "Figure01_PCA" in cli_txt
