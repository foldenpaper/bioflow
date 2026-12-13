from __future__ import annotations

import os
import zipfile

import pytest

from bioflow import bundle, paper


def test_exports_readable_files(tmp_path):
    pytest.importorskip("docx")
    excel = pytest.importorskip("openpyxl")
    from docx import Document

    (tmp_path / "report").mkdir()
    (tmp_path / "report" / "report.md").write_text("# Report\n\n## Results\nTrial.\n", encoding="utf-8")
    paper.draft(tmp_path)
    tables = tmp_path / "results" / "tables"
    tables.mkdir(parents=True)
    (tables / "counts.csv").write_text("gene,count\nA,20\n", encoding="utf-8")
    out = bundle.build(tmp_path, zip_output=True)
    assert Document(out / "manuscript.docx").paragraphs
    assert excel.load_workbook(out / "Supplementary_Tables.xlsx").worksheets[1]["A2"].value == "A"
    assert "README" in excel.load_workbook(out / "Source_Data.xlsx").sheetnames
    assert "manuscript.tex" in zipfile.ZipFile(out.with_suffix(".zip")).namelist()
    assert "FAIL" in (out / "submission_checklist.md").read_text(encoding="utf-8")


def test_failed_zip_publication_restores_previous_bundle(tmp_path, monkeypatch):
    pytest.importorskip("docx")
    pytest.importorskip("openpyxl")
    (tmp_path / "report").mkdir()
    (tmp_path / "report" / "report.md").write_text("# Trial\n\n## Results\nTrial.\n", encoding="utf-8")
    paper.draft(tmp_path)
    target = paper.folder(tmp_path) / "submission_bundle"
    target.mkdir()
    (target / "old.txt").write_bytes(b"old")
    archive = target.with_suffix(".zip")
    archive.write_bytes(b"original archive")
    real_replace = os.replace

    def fail_archive(src, dst):
        if dst == archive:
            raise PermissionError("archive in use")
        real_replace(src, dst)

    monkeypatch.setattr(os, "replace", fail_archive)
    with pytest.raises(PermissionError, match="archive in use"):
        bundle.build(tmp_path, zip_output=True)
    assert (target / "old.txt").read_bytes() == b"old"
    assert archive.read_bytes() == b"original archive"
    assert not list(target.parent.glob(".backup-*"))


def test_trace_panel_source_reviewer_reply_and_both_pdf_png(tmp_path, monkeypatch):
    pytest.importorskip("docx")
    excel = pytest.importorskip("openpyxl")
    figs = tmp_path / "results" / "figures"
    data = figs / "plot_data" / "toy" / "Fig1a.csv"
    data.parent.mkdir(parents=True)
    data.write_text("gene,effect\nMAPK1,-1\n", encoding="utf-8")
    (figs / "Fig1a.pdf").write_bytes(b"%PDF-1.4\n")
    (figs / "Fig1a.check.json").write_text('{"ok": true, "panels": ["a"]}', encoding="utf-8")
    monkeypatch.setattr(
        bundle.provenance,
        "trace",
        lambda *_args: {"from": [{"path": data.relative_to(tmp_path).as_posix(), "recorded": True}]},
    )
    (tmp_path / "report").mkdir()
    (tmp_path / "report" / "report.md").write_text("# Trial\n\n## Results\nFigure 1a.\n", encoding="utf-8")
    paper.draft(tmp_path)
    comment = paper.add_comment(tmp_path, 0, "Clarify the title")
    paper.set_comment(tmp_path, comment["id"], status="done", reply="Updated title")
    out = bundle.build(tmp_path)
    book = excel.load_workbook(out / "Source_Data.xlsx")
    assert book["README"]["C2"].value == bundle.provenance.sha256(data)
    assert book.worksheets[1]["A2"].value == "MAPK1"
    assert "Updated title" in (out / "Revision_Response.md").read_text(encoding="utf-8")
    assert "figures/Fig1a.pdf" in (out / "manuscript.tex").read_text(encoding="utf-8")


def test_bundle_rejects_symlinks_outside_project(tmp_path, make_symlink):
    pytest.importorskip("docx")
    excel = pytest.importorskip("openpyxl")
    outside = tmp_path / "outside_secret.csv"
    outside.write_text("secret,token\nhost,12345\n", encoding="utf-8")
    proj = tmp_path / "proj"
    (proj / "report").mkdir(parents=True)
    (proj / "report" / "report.md").write_text("# Safe\n\n## Results\nClean.\n", encoding="utf-8")
    paper.draft(proj)
    tdir = proj / "results" / "tables"
    tdir.mkdir(parents=True)
    (tdir / "legit.csv").write_text("gene,val\nA,1\n", encoding="utf-8")
    make_symlink(tdir / "leak.csv", outside)

    out = bundle.build(proj)
    wb = excel.load_workbook(out / "Supplementary_Tables.xlsx")
    assert len(wb.sheetnames) == 2  # README + legit only; symlink was skipped!
    checklist = (out / "submission_checklist.md").read_text(encoding="utf-8")
    assert "leak.csv" in checklist
