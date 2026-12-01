"""Tests for BioFlow Resource Library (bioflow.library, enrich, memory, notebook, HTTP API, CLI)."""
from __future__ import annotations

import contextlib
import http.client
import json
import os
import shutil
import socket
import subprocess
import sys
import threading
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from http.server import ThreadingHTTPServer
from pathlib import Path
from xml.sax.saxutils import escape as xml_escape

import pytest

from bioflow import enrich, library, memory, notebook as nb, notebook_server
from bioflow.project import ROOT


@pytest.fixture(autouse=True)
def _isolate_library_env(tmp_path, monkeypatch):
    """Keep all tests isolated from real Google Drive / ~/.bioflow paths."""
    monkeypatch.setenv("BIOFLOW_PROJECTS", str(tmp_path / "_isolated_projects"))
    monkeypatch.setenv("BIOFLOW_LIBRARY", str(tmp_path / "_isolated_projects" / "_library"))
    monkeypatch.setenv("BIOFLOW_MEMORY_DB", str(tmp_path / "_isolated_mem" / "memory.sqlite"))
    monkeypatch.setenv("BIOFLOW_LESSON_HITS", str(tmp_path / "_isolated_mem" / "hits.jsonl"))


# ---------------------------------------------------------------------------
# Synthetic OOXML (.xlsx) and ZIP helpers
# ---------------------------------------------------------------------------

def _col_letter(idx: int) -> str:
    out = ""
    n = idx + 1
    while n > 0:
        n, rem = divmod(n - 1, 26)
        out = chr(ord("A") + rem) + out
    return out


def _make_xlsx(
    path: Path,
    sheets: list[tuple[str, list[list[object]]]],
    *,
    shared_strings: list[str | list[str]] | None = None,
) -> Path:
    """Create a minimal synthetic OOXML .xlsx file.

    Cell values can be:
    - ``("s", idx)`` for shared string index
    - ``("inline", text)`` for inlineStr
    - ``("num", val)`` for numeric <v>
    - ``str`` / ``int`` / ``None`` (strings placed inline, ints as numeric)
    ``shared_strings`` items may be ``str`` (plain ``<t>``) or ``list[str]`` (rich-text ``<r><t>``).
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    wb_ns = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    r_ns = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
    rel_ns = "http://schemas.openxmlformats.org/package/2006/relationships"

    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr(
            "[Content_Types].xml",
            '<?xml version="1.0" encoding="UTF-8"?>'
            '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
            '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
            '<Default Extension="xml" ContentType="application/xml"/>'
            '<Override PartName="/xl/workbook.xml" '
            'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
            "</Types>",
        )
        zf.writestr(
            "_rels/.rels",
            '<?xml version="1.0" encoding="UTF-8"?>'
            f'<Relationships xmlns="{rel_ns}">'
            '<Relationship Id="rId1" '
            'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" '
            'Target="xl/workbook.xml"/>'
            "</Relationships>",
        )

        if shared_strings is not None:
            si_xml = []
            for item in shared_strings:
                if isinstance(item, list):
                    runs = "".join(f"<r><t>{xml_escape(seg)}</t></r>" for seg in item)
                    si_xml.append(f"<si>{runs}</si>")
                else:
                    si_xml.append(f"<si><t>{xml_escape(str(item))}</t></si>")
            zf.writestr(
                "xl/sharedStrings.xml",
                f'<?xml version="1.0" encoding="UTF-8"?><sst xmlns="{wb_ns}">{"".join(si_xml)}</sst>',
            )

        wb_sheets = []
        rel_items = []
        for idx, (sname, rows) in enumerate(sheets, start=1):
            rid = f"rId{idx}"
            wb_sheets.append(f'<sheet name="{xml_escape(sname)}" sheetId="{idx}" r:id="{rid}"/>')
            rel_items.append(
                f'<Relationship Id="{rid}" '
                'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" '
                f'Target="worksheets/sheet{idx}.xml"/>'
            )

            row_xml = []
            for r_i, row in enumerate(rows, start=1):
                c_xml = []
                for c_i, val in enumerate(row):
                    if val is None or val == "":
                        continue
                    ref = f"{_col_letter(c_i)}{r_i}"
                    if isinstance(val, tuple):
                        kind, raw = val
                        if kind == "s":
                            c_xml.append(f'<c r="{ref}" t="s"><v>{int(raw)}</v></c>')
                        elif kind == "inline":
                            c_xml.append(f'<c r="{ref}" t="inlineStr"><is><t>{xml_escape(str(raw))}</t></is></c>')
                        else:
                            c_xml.append(f'<c r="{ref}"><v>{xml_escape(str(raw))}</v></c>')
                    elif isinstance(val, (int, float)):
                        c_xml.append(f'<c r="{ref}"><v>{val}</v></c>')
                    else:
                        c_xml.append(f'<c r="{ref}" t="inlineStr"><is><t>{xml_escape(str(val))}</t></is></c>')
                if c_xml:
                    row_xml.append(f'<row r="{r_i}">{"".join(c_xml)}</row>')

            zf.writestr(
                f"xl/worksheets/sheet{idx}.xml",
                f'<?xml version="1.0" encoding="UTF-8"?><worksheet xmlns="{wb_ns}">'
                f'<sheetData>{"".join(row_xml)}</sheetData></worksheet>',
            )

        zf.writestr(
            "xl/workbook.xml",
            f'<?xml version="1.0" encoding="UTF-8"?>'
            f'<workbook xmlns="{wb_ns}" xmlns:r="{r_ns}">'
            f'<sheets>{"".join(wb_sheets)}</sheets></workbook>',
        )
        zf.writestr(
            "xl/_rels/workbook.xml.rels",
            f'<?xml version="1.0" encoding="UTF-8"?>'
            f'<Relationships xmlns="{rel_ns}">{"".join(rel_items)}</Relationships>',
        )
    return path


def _make_macos_non_utf8_flag_zip(path: Path, entries: list[tuple[str, bytes]]) -> Path:
    """Create a ZIP where non-ASCII filenames are stored as raw UTF-8 WITHOUT bit 0x800 (macOS behavior)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    replacements: list[tuple[bytes, bytes]] = []
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for idx, (name, data) in enumerate(entries):
            raw_utf8 = name.encode("utf-8")
            if raw_utf8.isascii():
                zf.writestr(name, data)
            else:
                # Same byte length ASCII placeholder -> bit 0x800 stays 0 in both local & central headers
                placeholder = f"P{idx:02d}_" + ("x" * (len(raw_utf8) - 4))
                assert len(placeholder.encode("ascii")) == len(raw_utf8)
                zf.writestr(placeholder, data)
                replacements.append((placeholder.encode("ascii"), raw_utf8))

    blob = path.read_bytes()
    for ph, utf8_b in replacements:
        assert blob.count(ph) == 2  # local file header + central directory header
        blob = blob.replace(ph, utf8_b)
    path.write_bytes(blob)
    return path


def _seed_memory_repo(tmp_path: Path) -> Path:
    root = tmp_path / "repo"
    shutil.copytree(ROOT / "methods", root / "methods")
    shutil.copytree(ROOT / "skills", root / "skills")
    shutil.copy(ROOT / "AGENTS.md", root / "AGENTS.md")
    shutil.copy(ROOT / "style.json", root / "style.json")
    (root / "learn").mkdir()
    shutil.copy(ROOT / "learn" / "watch.yaml", root / "learn" / "watch.yaml")
    (root / "LESSONS.md").write_text("# Lessons learned\n", encoding="utf-8")
    return root


# ---------------------------------------------------------------------------
# 1. Pure-Python .xlsx parser + .gmt, .csv, .tsv
# ---------------------------------------------------------------------------

def test_xlsx_parser_shared_strings_rich_text_all_sheet_and_banner(tmp_path):
    shared = [
        "term",               # 0
        ["ge", "ne"],         # 1 (rich-text <r><t>)
        "Mech_Core",          # 2
        "YAP1",               # 3
        "WWTR1",              # 4
        "NA",                 # 5
        "PIEZO1",             # 6
        ["Mech_", "Extra"],   # 7 (rich-text <r><t>)
    ]
    sheets = [
        ("Summary", [["Ignored_Set"], ["TP53"]]),
        ("ALL", [
            ["Curated Mechanobiology Master Table"],  # banner row (1 non-empty cell)
            [("s", 0), ("s", 1)],                      # term, gene
            [("s", 2), ("s", 3)],
            [("s", 2), ("s", 4)],
            [("s", 2), ("s", 3)],                      # duplicate YAP1
            [("s", 2), ("s", 5)],                      # NA token
            [("s", 2), "-"],                           # dash token
            [("s", 7), ("s", 6)],                      # rich-text set name
            [("s", 7), ("inline", "LMNA")],            # inlineStr gene
        ]),
    ]
    xlsx = _make_xlsx(tmp_path / "mechano.xlsx", sheets, shared_strings=shared)
    parsed = library.parse_geneset_file(xlsx)
    assert parsed == {
        "Mech_Core": ["YAP1", "WWTR1"],
        "Mech_Extra": ["PIEZO1", "LMNA"],
    }


def test_xlsx_parser_wide_multicolumn_banner_and_multisheet_merge(tmp_path):
    sheets = [
        ("PanelA", [
            ["Table S1: Wide Gene Panels"],             # banner row
            ["Set_Alpha", None, "Set_Beta", "NA"],     # sparse col C skips col B
            ["COL1A1", None, "ITGB1", "IGNORE"],
            ["FN1", None, "VCL", None],
            ["COL1A1", None, "none", None],
        ]),
        ("PanelB", [
            ["Set_Beta", "Set_Gamma"],
            ["ITGB1", "ACTA2"],
            ["PXN", "TAGLN"],
        ]),
    ]
    xlsx = _make_xlsx(tmp_path / "wide.xlsx", sheets)
    parsed = library.parse_geneset_file(xlsx)
    assert parsed == {
        "Set_Alpha": ["COL1A1", "FN1"],
        "Set_Beta": ["ITGB1", "VCL", "PXN"],
        "Set_Gamma": ["ACTA2", "TAGLN"],
    }


def test_parse_gmt_csv_tsv_and_single_col(tmp_path):
    gmt = tmp_path / "sets.gmt"
    gmt.write_text(
        "SetOne\tdesc\tYAP1\tTAZ\tNA\tYAP1\n"
        "BadLineOnlyTwoCols\tdesc\n"
        "SetOne\tdesc2\tPIEZO1\n"
        "SetTwo\thttp://example.org\tLMNA\t-\n",
        encoding="utf-8",
    )
    assert library.parse_geneset_file(gmt) == {
        "SetOne": ["YAP1", "TAZ", "PIEZO1"],
        "SetTwo": ["LMNA"],
    }

    csv_long = tmp_path / "long.csv"
    csv_long.write_text("\ufeffpathway,gene_symbol\nStiffness,LOX\nStiffness,COL1A1\nStiffness,LOX\n", encoding="utf-8")
    assert library.parse_geneset_file(csv_long) == {"Stiffness": ["LOX", "COL1A1"]}

    tsv_wide = tmp_path / "wide.tsv"
    tsv_wide.write_text("Banner only\nPanel1\tPanel2\nACTB\tMMP9\nVIM\tna\n", encoding="utf-8")
    assert library.parse_geneset_file(tsv_wide) == {"Panel1": ["ACTB", "VIM"], "Panel2": ["MMP9"]}

    single = tmp_path / "single.csv"
    single.write_text("Custom Signature\nSOX9\nRUNX2\n", encoding="utf-8")
    assert library.parse_geneset_file(single) == {"Custom Signature": ["SOX9", "RUNX2"]}

    with pytest.raises(ValueError, match="unsupported"):
        library.parse_geneset_file(tmp_path / "bad.pdf")


# ---------------------------------------------------------------------------
# 2. Zip import: macOS non-0x800 UTF-8 Chinese, junk, wrapper, zip-slip, symlink
# ---------------------------------------------------------------------------

def test_zip_import_macos_chinese_junk_and_wrapper_stripping(tmp_path):
    base = tmp_path / "projects"
    zpath = tmp_path / "archive.zip"
    gmt_bytes = b"MechanoSet\tsrc\tYAP1\tWWTR1\tPIEZO1\n"
    _make_macos_non_utf8_flag_zip(zpath, [
        ("力学资料包/子目录/核心基因集.gmt", gmt_bytes),
        ("力学资料包/文献/综述文献.pdf", b"%PDF-1.4\n%fake\n"),
        ("__MACOSX/力学资料包/._核心基因集.gmt", b"appledouble"),
        ("力学资料包/.DS_Store", b"junk"),
        ("力学资料包/._hidden.txt", b"junk"),
        ("力学资料包/.Rproj.user/session.txt", b"junk"),
        ("力学资料包/Thumbs.db", b"junk"),
    ])

    meta = library.add_resource(zpath, base=base, rid="mech_zh", title="力学测试库")
    rel_paths = [f["path"] for f in meta["files"]]
    assert set(rel_paths) == {"文献/综述文献.pdf", "子目录/核心基因集.gmt"}
    assert all("__MACOSX" not in p and ".DS_Store" not in p and "._" not in p and ".Rproj.user" not in p for p in rel_paths)
    assert meta["genesets"]["n_sets"] == 1
    assert meta["genesets"]["n_unique_genes"] == 3
    assert library.load_genesets("mech_zh", base=base) == {"MechanoSet": ["YAP1", "WWTR1", "PIEZO1"]}


@pytest.mark.parametrize("bad_entry,is_symlink,msg", [
    ("../escape.txt", False, "path traversal"),
    ("sub/../../escape.txt", False, "path traversal"),
    ("/abs/escape.txt", False, "unsafe path"),
    ("good_link.txt", True, "symlink"),
])
def test_zip_rejects_traversal_and_symlinks(tmp_path, bad_entry, is_symlink, msg):
    base = tmp_path / "projects"
    zpath = tmp_path / "bad.zip"
    with zipfile.ZipFile(zpath, "w") as zf:
        info = zipfile.ZipInfo(bad_entry)
        if is_symlink:
            info.create_system = 3
            info.external_attr = 0o120777 << 16
        zf.writestr(info, b"payload")

    with pytest.raises(ValueError, match=msg):
        library.add_resource(zpath, base=base, rid="bad_zip")
    assert not (base / "_library" / "bad_zip").exists()


def test_zip_rejects_junk_only_archive(tmp_path):
    base = tmp_path / "projects"
    zpath = tmp_path / "junk_only.zip"
    with zipfile.ZipFile(zpath, "w") as zf:
        zf.writestr("__MACOSX/._a.gmt", b"x")
        zf.writestr(".DS_Store", b"y")
    with pytest.raises(ValueError, match="no usable files"):
        library.add_resource(zpath, base=base, rid="junk_only")


# ---------------------------------------------------------------------------
# 3. Full lifecycle, load_genesets, search_genes
# ---------------------------------------------------------------------------

def test_resource_lifecycle_filters_load_and_search(tmp_path):
    base = tmp_path / "projects"
    src_dir = tmp_path / "src_folder"
    src_dir.mkdir()
    (src_dir / "panel.Hs.gmt").write_text(
        "Stiffness_Up\tdesc\tYAP1\tWWTR1\tCTGF\nFocal_Adhesion\tdesc\tITGB1\tPXN\tPIEZO1\n",
        encoding="utf-8",
    )
    (src_dir / "notes.txt").write_text("protocol notes", encoding="utf-8")

    # add_resource from folder
    meta = library.add_resource(
        src_dir,
        base=base,
        rid="mech_panel",
        title="Mechano Panel",
        tags=["mechano", "stiffness"],
        description="Human stiffness gene sets",
    )
    assert meta["kind"] == "gene_sets"
    assert meta["organism"] == "Homo sapiens"
    assert meta["genesets"]["n_sets"] == 2
    assert meta["genesets"]["n_unique_genes"] == 6

    # overwrite guard & overwrite=True
    with pytest.raises(FileExistsError):
        library.add_resource(src_dir, base=base, rid="mech_panel")
    single_pdf = tmp_path / "paper_only.pdf"
    single_pdf.write_bytes(b"%PDF-1.4\n")
    lit_meta = library.add_resource(single_pdf, base=base, rid="lit_ref", tags=["review"])
    assert lit_meta["kind"] == "literature"

    # add_files (file + subdir + zip)
    extra_txt = tmp_path / "extra.txt"
    extra_txt.write_text("extra", encoding="utf-8")
    extra_zip = tmp_path / "more.zip"
    with zipfile.ZipFile(extra_zip, "w") as zf:
        zf.writestr("sub_file.csv", "term,gene\nExtraSet,LMNA\n")
    after_add = library.add_files("mech_panel", [extra_txt, extra_zip], base=base, subdir="suppl")
    paths = [f["path"] for f in after_add["files"]]
    assert "suppl/extra.txt" in paths and "suppl/sub_file.csv" in paths
    with pytest.raises(ValueError, match="invalid subdir"):
        library.add_files("mech_panel", extra_txt, base=base, subdir="../bad")

    # refresh_resource with explicit geneset_file override
    refreshed = library.refresh_resource("mech_panel", base=base, geneset_file="suppl/sub_file.csv")
    assert refreshed["genesets"]["n_sets"] == 1
    assert list(library.load_genesets("mech_panel", base=base)) == ["ExtraSet"]
    # refresh back to auto-discovery (top-level GMT takes precedence)
    restored = library.refresh_resource("mech_panel", base=base)
    assert restored["genesets"]["n_sets"] == 2

    # update_resource
    updated = library.update_resource(
        "mech_panel",
        base=base,
        title="Updated Mechano Panel",
        kind="markers",
        organism="Homo sapiens",
        tags=["mechano", "updated"],
        description="Updated description",
        readme="# Custom README\n\nCurated notes for mechanical memory.\n",
    )
    assert updated["title"] == "Updated Mechano Panel"
    assert updated["kind"] == "markers"
    detail = library.get_resource("mech_panel", base=base)
    assert detail["has_gmt"] is True
    assert "Curated notes" in detail["readme"]
    assert "library:mech_panel" in detail["usage"]["plan_yaml"]

    # list_resources with kind / tag filters
    assert [r["id"] for r in library.list_resources(base=base, kind="markers")] == ["mech_panel"]
    assert [r["id"] for r in library.list_resources(base=base, tag="review")] == ["lit_ref"]
    assert len(library.list_resources(base=base)) == 2

    # load_genesets variants
    assert set(library.load_genesets("mech_panel", base=base)) == {"Stiffness_Up", "Focal_Adhesion"}
    assert set(library.load_genesets("library:mech_panel", base=base)) == {"Stiffness_Up", "Focal_Adhesion"}
    assert set(library.load_genesets("lib:mech_panel", base=base)) == {"Stiffness_Up", "Focal_Adhesion"}
    assert library.load_genesets("library:mech_panel/Stiffness_Up", base=base) == {
        "Stiffness_Up": ["YAP1", "WWTR1", "CTGF"]
    }
    assert library.load_genesets("library:mech_panel/Focal_Adhesion,Stiffness_Up", base=base) == {
        "Focal_Adhesion": ["ITGB1", "PXN", "PIEZO1"],
        "Stiffness_Up": ["YAP1", "WWTR1", "CTGF"],
    }
    with pytest.raises(KeyError):
        library.load_genesets("library:mech_panel/NonExistent", base=base)
    with pytest.raises(FileNotFoundError):
        library.load_genesets("lit_ref", base=base)

    # search_genes: exact, partial, set_name, resource_meta
    exact_hits = library.search_genes("yap1", base=base)
    assert exact_hits[0]["match_type"] == "gene_exact"
    assert exact_hits[0]["set_name"] == "Stiffness_Up"
    assert exact_hits[0]["matched_genes"] == ["YAP1"]

    partial_hits = library.search_genes("PIE", base=base)
    assert any(h["match_type"] == "gene_partial" and "PIEZO1" in h["matched_genes"] for h in partial_hits)

    set_hits = library.search_genes("Adhesion", base=base)
    assert any(h["match_type"] == "set_name" and h["set_name"] == "Focal_Adhesion" for h in set_hits)

    meta_hits = library.search_genes("paper_only", base=base)
    assert any(h["match_type"] == "resource_meta" and h["resource_id"] == "lit_ref" for h in meta_hits)

    # delete_resource
    assert library.delete_resource("lit_ref", base=base) is True
    assert [r["id"] for r in library.list_resources(base=base)] == ["mech_panel"]


# ---------------------------------------------------------------------------
# 4. enrich.to_net without decoupler
# ---------------------------------------------------------------------------

def test_enrich_to_net_library_and_gmt_without_decoupler(tmp_path, monkeypatch):
    base = tmp_path / "projects"
    gmt = tmp_path / "custom.gmt"
    gmt.write_text("SetA\tdesc\tYAP1\tTAZ\nSetB\tdesc\tPIEZO1\n", encoding="utf-8")
    library.add_resource(gmt, base=base, rid="my_sets")

    real_import = __import__

    def _block_decoupler(name, *args, **kwargs):
        if name == "decoupler" or name.startswith("decoupler."):
            raise AssertionError("decoupler should not be imported for library: or .gmt")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr("builtins.__import__", _block_decoupler)

    net_all = enrich.to_net("library:my_sets", base=base)
    assert list(net_all.columns) == ["source", "target"]
    assert len(net_all) == 3
    assert set(net_all["source"]) == {"SetA", "SetB"}

    net_one = enrich.to_net("library:my_sets/SetA", base=base)
    assert len(net_one) == 2
    assert set(net_one["target"]) == {"YAP1", "TAZ"}

    net_gmt_path = enrich.to_net(gmt, weighted=True)
    assert list(net_gmt_path.columns) == ["source", "target", "weight"]
    assert len(net_gmt_path) == 3

    net_gmt_str = enrich.to_net(str(gmt))
    assert len(net_gmt_str) == 3


# ---------------------------------------------------------------------------
# 5. memory.build_index + memory.search
# ---------------------------------------------------------------------------

def test_memory_indexes_library_meta_chinese_files_readme_and_genes(tmp_path):
    root = _seed_memory_repo(tmp_path)
    base = tmp_path / "projects"
    db = tmp_path / "mem.sqlite"

    src = tmp_path / "zh_lib"
    src.mkdir()
    (src / "力学附表.gmt").write_text("Stiff_Pathway\tdesc\tYAP1\tPIEZO1\tWWTR1\n", encoding="utf-8")
    (src / "机械记忆综述.pdf").write_bytes(b"%PDF-1.4\n")
    library.add_resource(
        src,
        base=base,
        rid="mechano_lib",
        title="力学信号库",
        tags=["mechanobiology", "机械记忆"],
        description="细胞外基质刚度与力学转导基因集",
    )
    library.update_resource(
        "mechano_lib",
        base=base,
        readme="# 力学信号库\n\n## 实验笔记\n\n高刚度基质激活 YAP1 核转位与机械记忆。\n",
    )

    info = memory.build_index(base=base, root=root, db_path=db)
    assert info["counts"].get("library", 0) >= 3

    # 1) Chinese filename / metadata
    meta_hits = memory.search("机械记忆综述", kind="library", db_path=db, base=base, root=root, log_lesson_hits=False)
    assert any(h["source_file"] == "_library/mechano_lib/meta.yaml" for h in meta_hits)

    # 2) README notes
    readme_hits = memory.search("核转位", kind="library", db_path=db, base=base, root=root, log_lesson_hits=False)
    assert any(h["source_file"] == "_library/mechano_lib/README.md" for h in readme_hits)

    # 3) Individual gene symbol
    gene_hits = memory.search("PIEZO1", kind="library", db_path=db, base=base, root=root, log_lesson_hits=False)
    assert any(
        h["source_file"] == "_library/mechano_lib/genesets.json"
        and h["entity_id"] == "mechano_lib/Stiff_Pathway"
        for h in gene_hits
    )


# ---------------------------------------------------------------------------
# 6. notebook.list_projects & notebook.sync_projects
# ---------------------------------------------------------------------------

def test_notebook_ignores_and_preserves_library(tmp_path):
    local = tmp_path / "local"
    vm = tmp_path / "vm"
    local.mkdir()
    vm.mkdir()

    # Even if _library contains project-like files, list_projects must ignore it
    lib_local = local / "_library" / "keep_me"
    lib_local.mkdir(parents=True)
    (lib_local / "meta.yaml").write_text("id: keep_me\n", encoding="utf-8")
    (lib_local / "project.json").write_text('{"topic":"not a project"}', encoding="utf-8")

    p_local = local / "liver_ir"
    p_local.mkdir()
    (p_local / "project.json").write_text('{"topic":"Liver IR"}', encoding="utf-8")
    nb.init_notebook(p_local)

    assert nb.list_projects(local) == [p_local]

    # VM has a project update and its own _library dir
    p_vm = vm / "liver_ir"
    p_vm.mkdir()
    (p_vm / "results").mkdir()
    (p_vm / "results" / "out.csv").write_text("a\n1\n", encoding="utf-8")
    lib_vm = vm / "_library" / "vm_only"
    lib_vm.mkdir(parents=True)
    (lib_vm / "meta.yaml").write_text("id: vm_only\n", encoding="utf-8")

    synced = nb.sync_projects(vm, local)
    assert synced == ["liver_ir"]
    assert (p_local / "results" / "out.csv").exists()
    assert (lib_local / "meta.yaml").exists()
    assert not (local / "_library" / "vm_only").exists()


# ---------------------------------------------------------------------------
# 7. notebook_server HTTP tests
# ---------------------------------------------------------------------------

@contextlib.contextmanager
def _running_server(base: Path, *, readonly: bool = False):
    srv = ThreadingHTTPServer(("127.0.0.1", 0), notebook_server.make_handler(base, readonly=readonly))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        yield f"http://127.0.0.1:{srv.server_address[1]}", srv.server_address[1]
    finally:
        srv.shutdown()
        srv.server_close()


def _http_req(
    url: str,
    *,
    method: str = "GET",
    body: bytes | None = None,
    headers: dict[str, str] | None = None,
) -> tuple[int, dict[str, str], bytes]:
    req = urllib.request.Request(url, data=body, method=method, headers=headers or {})
    try:
        with urllib.request.urlopen(req) as resp:
            return resp.status, {k.lower(): v for k, v in resp.headers.items()}, resp.read()
    except urllib.error.HTTPError as err:
        return err.code, {k.lower(): v for k, v in err.headers.items()}, err.read()


def test_notebook_server_library_http_api(tmp_path):
    base = tmp_path / "projects"
    base.mkdir()

    # Build upload payloads: zip with Chinese PDF + GMT, plus standalone GMT
    zip_path = tmp_path / "upload.zip"
    with zipfile.ZipFile(zip_path, "w") as zf:
        zf.writestr("力学综述.pdf", b"%PDF-1.4\n%hello-pdf\n")
        zf.writestr("notes.txt", b"plain text note")
        zf.writestr("mech.gmt", "Mech_Core\tdesc\tYAP1\tPIEZO1\n")

    gmt_bytes = b"DirectSet\tdesc\tLMNA\tVCL\n"

    with _running_server(base) as (url, port):
        # Root HTML contains 资料库 & #/lib
        code, _, html = _http_req(f"{url}/")
        assert code == 200
        html_txt = html.decode("utf-8")
        assert "资料库" in html_txt and "#/lib" in html_txt

        # Upload ZIP
        qs = urllib.parse.urlencode({
            "filename": "upload.zip",
            "id": "http_mech",
            "title": "HTTP Mechano",
            "tags": "mech,http",
        })
        code, _, data = _http_req(
            f"{url}/api/library/upload?{qs}",
            method="POST",
            body=zip_path.read_bytes(),
            headers={"Content-Type": "application/octet-stream"},
        )
        assert code == 200
        up_json = json.loads(data)
        assert up_json["ok"] is True and up_json["resource"]["id"] == "http_mech"

        # Upload standalone GMT
        code, _, data = _http_req(
            f"{url}/api/library/upload?filename=direct.gmt&id=direct_gmt",
            method="POST",
            body=gmt_bytes,
            headers={"Content-Type": "application/octet-stream"},
        )
        assert code == 200 and json.loads(data)["resource"]["genesets"]["n_sets"] == 1

        # Append mode
        code, _, data = _http_req(
            f"{url}/api/library/upload?append=1&id=http_mech&filename=extra.txt&subdir=suppl",
            method="POST",
            body=b"appended content",
            headers={"Content-Type": "application/octet-stream"},
        )
        assert code == 200
        assert any(f["path"] == "suppl/extra.txt" for f in json.loads(data)["resource"]["files"])

        # GET /api/library
        code, _, data = _http_req(f"{url}/api/library")
        assert code == 200
        lib_list = json.loads(data)
        assert {r["id"] for r in lib_list["resources"]} == {"http_mech", "direct_gmt"}
        assert "gene_sets" in lib_list["kinds"]

        # GET /api/library/item
        code, _, data = _http_req(f"{url}/api/library/item?id=http_mech")
        assert code == 200
        item = json.loads(data)
        assert item["has_gmt"] is True and "library:http_mech" in item["usage"]["plan_yaml"]

        # GET /api/library/geneset
        code, _, data = _http_req(f"{url}/api/library/geneset?id=http_mech&set=Mech_Core")
        assert code == 200
        gs = json.loads(data)
        assert gs["genes"] == ["YAP1", "PIEZO1"] and gs["n_genes"] == 2

        # GET /api/library/search
        code, _, data = _http_req(f"{url}/api/library/search?q=PIEZO1")
        assert code == 200
        assert json.loads(data)["hits"][0]["resource_id"] == "http_mech"

        # GET /api/library/gmt
        code, hdrs, body = _http_req(f"{url}/api/library/gmt?id=http_mech")
        assert code == 200
        assert hdrs.get("x-content-type-options") == "nosniff"
        assert 'filename="http_mech.gmt"' in hdrs.get("content-disposition", "")
        assert b"YAP1\tPIEZO1" in body

        # GET /api/library/file: inline PDF with Chinese filename RFC 5987
        pdf_q = urllib.parse.urlencode({"id": "http_mech", "path": "力学综述.pdf", "inline": "1"})
        code, hdrs, body = _http_req(f"{url}/api/library/file?{pdf_q}")
        assert code == 200
        assert body == b"%PDF-1.4\n%hello-pdf\n"
        assert hdrs.get("x-content-type-options") == "nosniff"
        cd_pdf = hdrs.get("content-disposition", "")
        assert cd_pdf.startswith("inline;")
        assert f"filename*=UTF-8''{urllib.parse.quote('力学综述.pdf')}" in cd_pdf

        # GET /api/library/file: inline=1 on non-PDF/image stays attachment
        txt_q = urllib.parse.urlencode({"id": "http_mech", "path": "notes.txt", "inline": "1"})
        code, hdrs, body = _http_req(f"{url}/api/library/file?{txt_q}")
        assert code == 200 and body == b"plain text note"
        assert hdrs.get("x-content-type-options") == "nosniff"
        assert hdrs.get("content-disposition", "").startswith("attachment;")

        # GET /api/library/file: traversal & symlink 404
        for bad in ("../meta.yaml", "suppl/../../meta.yaml"):
            bad_q = urllib.parse.urlencode({"id": "http_mech", "path": bad})
            code, _, _ = _http_req(f"{url}/api/library/file?{bad_q}")
            assert code == 404

        sym_target = tmp_path / "secret.txt"
        sym_target.write_text("secret", encoding="utf-8")
        sym_path = base / "_library" / "http_mech" / "files" / "leak.txt"
        sym_path.symlink_to(sym_target)
        code, _, _ = _http_req(f"{url}/api/library/file?id=http_mech&path=leak.txt")
        assert code == 404

        # Upload validation errors: bad Origin 403, wrong Content-Type 415, missing/zero Content-Length 400, oversized 413
        code, _, _ = _http_req(
            f"{url}/api/library/upload?filename=a.gmt",
            method="POST",
            body=gmt_bytes,
            headers={"Content-Type": "application/octet-stream", "Origin": "http://evil.example"},
        )
        assert code == 403

        code, _, _ = _http_req(
            f"{url}/api/library/upload?filename=a.gmt",
            method="POST",
            body=gmt_bytes,
            headers={"Content-Type": "application/json"},
        )
        assert code == 415

        code, _, _ = _http_req(
            f"{url}/api/library/upload?filename=a.gmt",
            method="POST",
            body=b"",
            headers={"Content-Type": "application/octet-stream"},
        )
        assert code == 400

        # Send Content-Length > _MAX_UPLOAD_BYTES (server rejects with 413 before reading body)
        with socket.create_connection(("127.0.0.1", port), timeout=5) as sock:
            raw_req = (
                f"POST /api/library/upload?filename=huge.zip HTTP/1.1\r\n"
                f"Host: 127.0.0.1:{port}\r\n"
                f"Content-Type: application/octet-stream\r\n"
                f"Content-Length: {notebook_server._MAX_UPLOAD_BYTES + 1}\r\n"
                f"Connection: close\r\n\r\n"
            ).encode("ascii")
            sock.sendall(raw_req)
            resp_head = sock.recv(4096).decode("latin-1", errors="replace")
        assert resp_head.startswith("HTTP/1.0 413") or resp_head.startswith("HTTP/1.1 413")

        # POST /api/library/update
        code, _, data = _http_req(
            f"{url}/api/library/update",
            method="POST",
            body=json.dumps({
                "id": "http_mech",
                "title": "Edited Title",
                "tags": "edited,tag2",
                "readme": "# Updated via HTTP\n",
            }).encode("utf-8"),
            headers={"Content-Type": "application/json"},
        )
        assert code == 200
        upd = json.loads(data)["resource"]
        assert upd["title"] == "Edited Title" and upd["tags"] == ["edited", "tag2"]
        assert "Updated via HTTP" in upd["readme"]

        # POST /api/library/delete
        code, _, data = _http_req(
            f"{url}/api/library/delete",
            method="POST",
            body=json.dumps({"id": "direct_gmt"}).encode("utf-8"),
            headers={"Content-Type": "application/json"},
        )
        assert code == 200
        assert [r["id"] for r in json.loads(data)["resources"]] == ["http_mech"]
        code, _, _ = _http_req(f"{url}/api/library/item?id=direct_gmt")
        assert code == 404

    # Readonly server -> 403 on upload/update/delete
    with _running_server(base, readonly=True) as (ro_url, _):
        code, _, _ = _http_req(
            f"{ro_url}/api/library/upload?filename=ro.gmt",
            method="POST",
            body=gmt_bytes,
            headers={"Content-Type": "application/octet-stream"},
        )
        assert code == 403
        code, _, _ = _http_req(
            f"{ro_url}/api/library/update",
            method="POST",
            body=json.dumps({"id": "http_mech", "title": "Nope"}).encode("utf-8"),
            headers={"Content-Type": "application/json"},
        )
        assert code == 403
        code, _, _ = _http_req(
            f"{ro_url}/api/library/delete",
            method="POST",
            body=json.dumps({"id": "http_mech"}).encode("utf-8"),
            headers={"Content-Type": "application/json"},
        )
        assert code == 403


# ---------------------------------------------------------------------------
# 8. CLI smoke tests
# ---------------------------------------------------------------------------

def _run_cli(*args: str, env_base: Path) -> subprocess.CompletedProcess:
    env = dict(os.environ)
    env["BIOFLOW_PROJECTS"] = str(env_base)
    env["BIOFLOW_LIBRARY"] = str(env_base / "_library")
    return subprocess.run(
        [sys.executable, "-m", "bioflow", *args],
        cwd=str(ROOT),
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )


def test_cli_library_smoke(tmp_path):
    base = tmp_path / "projects"
    gmt = tmp_path / "cli_sets.gmt"
    gmt.write_text("Cli_Set_1\tdesc\tYAP1\tPIEZO1\n", encoding="utf-8")
    readme_in = tmp_path / "readme.md"
    readme_in.write_text("# CLI README\n\nUpdated from CLI.\n", encoding="utf-8")
    exported = tmp_path / "out" / "exported.gmt"

    res_add = _run_cli(
        "library", "add", str(gmt),
        "--id", "cli_res", "--title", "CLI Resource", "--tags", "cli,test",
        "--desc", "CLI smoke", "--base", str(base),
        env_base=base,
    )
    assert json.loads(res_add.stdout)["id"] == "cli_res"

    res_list = _run_cli("library", "list", "--base", str(base), env_base=base)
    assert "cli_res" in res_list.stdout and "CLI Resource" in res_list.stdout

    res_show = _run_cli("library", "show", "cli_res", "--base", str(base), env_base=base)
    assert "cli_res" in res_show.stdout and "Cli_Set_1" in res_show.stdout

    res_sets = _run_cli("library", "sets", "cli_res", "--base", str(base), env_base=base)
    assert "Cli_Set_1\t2\tYAP1, PIEZO1" in res_sets.stdout

    res_search = _run_cli("library", "search", "PIEZO1", "--base", str(base), env_base=base)
    assert "[gene_exact] cli_res/Cli_Set_1" in res_search.stdout

    res_upd = _run_cli(
        "library", "update", "cli_res",
        "--title", "CLI Updated", "--readme-file", str(readme_in), "--base", str(base),
        env_base=base,
    )
    assert json.loads(res_upd.stdout)["title"] == "CLI Updated"

    res_exp = _run_cli("library", "export", "cli_res", "--out", str(exported), "--base", str(base), env_base=base)
    assert exported.exists() and "YAP1\tPIEZO1" in exported.read_text(encoding="utf-8")
    assert str(exported) in res_exp.stdout

    res_rm = _run_cli("library", "remove", "cli_res", "--base", str(base), env_base=base)
    assert "removed cli_res" in res_rm.stdout

    res_empty = _run_cli("lib", "list", "--base", str(base), env_base=base)
    assert "no resources in _library/" in res_empty.stdout
