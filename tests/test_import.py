"""Tests for AI-first legacy project hooks in report, draft, and notebook."""
import json
from pathlib import Path

import pandas as pd

from bioflow import draft, notebook as nb, paper, report


def _make_adopted_project(base: Path) -> Path:
    proj = base / "apap_legacy"
    (proj / "results" / "tables" / "APAP_29").mkdir(parents=True)
    (proj / "results" / "figures").mkdir(parents=True)
    (proj / "literature" / "legacy_notes").mkdir(parents=True)

    (proj / "project.json").write_text(
        json.dumps({"topic": "APAP bulk legacy", "imported": True}, ensure_ascii=False),
        encoding="utf-8",
    )
    nb.init_notebook(proj, [])
    nb.upsert_dataset(
        proj, "APAP_29", title="APAP bulk 29 samples", modality="bulk RNA-seq",
        organism="Mus musculus", samples=29, role="主数据集", status="done",
    )
    nb.set_step(proj, "APAP_29", "04_differential", "done", method="imported (edgeR, DESeq2)")

    (proj / "results" / "figures" / "02_Volcano_grid.png").write_bytes(b"\x89PNG\r\nvolc")
    pd.DataFrame({
        "ens_name": ["ENSMUSG00000026628", "ENSMUSG00000005483"],
        "external_gene_name": ["Atf3", "Cyp7a1"],
        "DESeq2_log2FC": [7.91, -2.35],
        "edgeR_log2FC": [7.85, -2.10],
        "edgeR_padj": [1e-10, 1e-5],
    }).to_csv(proj / "results" / "tables" / "APAP_29" / "02_de_all.csv", index=False)

    manifest = {
        "version": 1,
        "imported_at": "2026-11-29T12:00:00+00:00",
        "source_root": "F:/BaiduSyncdisk/mouse_apap/result",
        "baidu_archive": "/mouse_apap/result",
        "dataset": "APAP_29",
        "summary": {"copied_count": 2, "copied_mb": 0.01, "pointer_count": 1, "pointer_mb": 186.4},
        "de_tables": [{
            "name": "02_de_all",
            "target_rel": "results/tables/APAP_29/02_de_all.csv",
            "gene_col": "external_gene_name",
            "lfc_col": "edgeR_log2FC",
            "padj_col": "edgeR_padj",
        }],
        "copied": [{
            "role": "table",
            "step": "04_differential",
            "rel_path": "02_差异表达分析/全部分析结果.csv",
            "target_rel": "results/tables/APAP_29/02_de_all.csv",
            "size_bytes": 120,
        }],
        "pointers": [{
            "rel_path": "02_差异表达分析/差异分析对象.rds",
            "baidu_path": "/mouse_apap/result/02_差异表达分析/差异分析对象.rds",
            "size_bytes": 195454566,
        }],
    }
    (proj / "import_manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    return proj


def test_imported_project_draft_report_paper_and_notebook_hooks(tmp_path):
    proj = _make_adopted_project(tmp_path)

    summ = nb.summarize(proj)
    assert summ["imported"]["pointer_count"] == 1
    assert summ["imported"]["baidu_archive"] == "/mouse_apap/result"
    assert summ["figures"] == ["02_Volcano_grid.png"]

    detail = nb.step_detail(proj, "APAP_29", "04_differential")
    assert len(detail["imported_tables"]) == 1 and detail["imported_tables"][0]["name"] == "02_de_all.csv"

    rep = draft.draft_report(proj)
    assert rep.is_file() and "import_manifest.json" in rep.read_text(encoding="utf-8")
    p1 = paper.draft(proj)
    assert p1.is_file() and "Figure 1" in p1.read_text(encoding="utf-8")

    # Imported R DE table (external_gene_name + edgeR_log2FC) powers number & direction checks
    rep.write_text(
        "# APAP\n\n## Results\nAtf3 was upregulated (log2FC 7.85), whereas Cyp7a1 was increased.\n",
        encoding="utf-8",
    )
    assert report.check_numbers(proj) == []
    bad_dir = report.check_directions(proj)
    assert len(bad_dir) == 1 and "Cyp7a1" in bad_dir[0]


def test_adopted_report_does_not_modify_source_table(tmp_path):
    p = _make_adopted_project(tmp_path)
    table = next((p / "results/tables").rglob("*.csv"))
    original = table.read_bytes()
    draft.draft_report(p)
    assert table.read_bytes() == original
