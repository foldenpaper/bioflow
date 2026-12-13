"""Tests for BioFlow Resource Library (bioflow.library, enrich, notebook, HTTP API, CLI)."""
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

from bioflow import draft, enrich, learn, library, notebook as nb, notebook_server, provenance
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


def test_notebook_server_rejects_symlinked_library_file(tmp_path, make_symlink):
    base = tmp_path / "projects"
    source = tmp_path / "notes.txt"
    source.write_text("note", encoding="utf-8")
    library.add_resource(source, base=base, rid="http_mech")
    outside = tmp_path / "secret.txt"
    outside.write_text("secret", encoding="utf-8")
    make_symlink(base / "_library" / "http_mech" / "files" / "leak.txt", outside)
    with _running_server(base) as (url, _):
        code, _, _ = _http_req(f"{url}/api/library/file?id=http_mech&path=leak.txt")
        assert code == 404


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
        # The library is a tab of the knowledge base: the header links #/kb, the KB tabs link #/lib
        code, _, html = _http_req(f"{url}/")
        assert code == 200
        html_txt = html.decode("utf-8")
        assert "知识库" in html_txt and "#/kb" in html_txt
        code, _, js = _http_req(f"{url}/assets/project.js")
        assert code == 200 and "资料库" in js.decode("utf-8") and "#/lib" in js.decode("utf-8")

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

        # GET /api/library/file: traversal 404
        for bad in ("../meta.yaml", "suppl/../../meta.yaml"):
            bad_q = urllib.parse.urlencode({"id": "http_mech", "path": bad})
            code, _, _ = _http_req(f"{url}/api/library/file?{bad_q}")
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

def _run_cli(
    *args: str,
    env_base: Path,
    module: str = "bioflow",
    check: bool = True,
) -> subprocess.CompletedProcess:
    env = dict(os.environ)
    env["BIOFLOW_PROJECTS"] = str(env_base)
    env["BIOFLOW_LIBRARY"] = str(env_base / "_library")
    return subprocess.run(
        [sys.executable, "-m", module, *args],
        cwd=str(ROOT),
        env=env,
        capture_output=True,
        text=True,
        check=check,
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


# ---------------------------------------------------------------------------
# 9. PR-review regressions & security boundary tests
# ---------------------------------------------------------------------------

def test_xlsx_security_caps_huge_coords_and_phonetic_rph(tmp_path, monkeypatch):
    wb_ns = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    r_ns = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
    rel_ns = "http://schemas.openxmlformats.org/package/2006/relationships"
    xlsx = tmp_path / "rph_and_huge_col.xlsx"

    with zipfile.ZipFile(xlsx, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr(
            "[Content_Types].xml",
            '<?xml version="1.0" encoding="UTF-8"?>'
            '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
            '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
            '<Default Extension="xml" ContentType="application/xml"/></Types>',
        )
        zf.writestr(
            "_rels/.rels",
            f'<?xml version="1.0" encoding="UTF-8"?><Relationships xmlns="{rel_ns}">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>'
            "</Relationships>",
        )
        zf.writestr(
            "xl/sharedStrings.xml",
            f'<?xml version="1.0" encoding="UTF-8"?><sst xmlns="{wb_ns}">'
            "<si><t>term</t></si>"
            "<si><t>gene</t></si>"
            "<si><r><t>Mech_</t></r><r><t>Set</t></r><rPh sb=\"0\" eb=\"2\"><t>PHONETIC</t></rPh></si>"
            "</sst>",
        )
        zf.writestr(
            "xl/workbook.xml",
            f'<?xml version="1.0" encoding="UTF-8"?><workbook xmlns="{wb_ns}" xmlns:r="{r_ns}">'
            '<sheets><sheet name="S1" sheetId="1" r:id="rId1"/></sheets></workbook>',
        )
        zf.writestr(
            "xl/_rels/workbook.xml.rels",
            f'<?xml version="1.0" encoding="UTF-8"?><Relationships xmlns="{rel_ns}">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet1.xml"/>'
            "</Relationships>",
        )
        zf.writestr(
            "xl/worksheets/sheet1.xml",
            f'<?xml version="1.0" encoding="UTF-8"?><worksheet xmlns="{wb_ns}"><sheetData>'
            '<row r="1"><c r="A1" t="s"><v>0</v></c><c r="B1" t="s"><v>1</v></c></row>'
            '<row r="2"><c r="A2" t="s"><v>2</v></c>'
            '<c r="B2" t="inlineStr"><is><t>YAP1</t><rPh sb="0" eb="1"><t>NOPE</t></rPh></is></c>'
            '<c r="ZZZZZZZ2" t="inlineStr"><is><t>CLAMPED</t></is></c></row>'
            f'<row r="{library.MAX_XLSX_ROWS + 5}"><c r="A{library.MAX_XLSX_ROWS + 5}" t="inlineStr"><is><t>SKIP_ROW</t></is></c></row>'
            "</sheetData></worksheet>",
        )

    sheets = library._read_xlsx_sheets(xlsx)
    assert len(sheets) == 1
    _, rows = sheets[0]
    assert len(rows) == 2
    assert len(rows[1]) == library.MAX_XLSX_COLS
    assert library.parse_geneset_file(xlsx) == {"Mech_Set": ["YAP1"]}

    monkeypatch.setattr(library, "MAX_ZIP_BYTES", 128)
    with pytest.raises(ValueError, match="xlsx uncompressed"):
        library._read_xlsx_sheets(xlsx)


def test_xlsx_sparse_row_cell_budget_blocks_oom(tmp_path):
    wb_ns = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    r_ns = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
    rel_ns = "http://schemas.openxmlformats.org/package/2006/relationships"
    sparse_xlsx = tmp_path / "sparse_3000.xlsx"
    rows_xml = "".join(
        f'<row r="{i}"><c r="A{i}" t="inlineStr"><is><t>G{i}</t></is></c>'
        f'<c r="XFD{i}" t="inlineStr"><is><t>X{i}</t></is></c></row>'
        for i in range(1, 3001)
    )
    with zipfile.ZipFile(sparse_xlsx, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr(
            "[Content_Types].xml",
            '<?xml version="1.0" encoding="UTF-8"?>'
            '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
            '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
            '<Default Extension="xml" ContentType="application/xml"/></Types>',
        )
        zf.writestr(
            "_rels/.rels",
            f'<?xml version="1.0" encoding="UTF-8"?><Relationships xmlns="{rel_ns}">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>'
            "</Relationships>",
        )
        zf.writestr(
            "xl/workbook.xml",
            f'<?xml version="1.0" encoding="UTF-8"?><workbook xmlns="{wb_ns}" xmlns:r="{r_ns}">'
            '<sheets><sheet name="Sparse" sheetId="1" r:id="rId1"/></sheets></workbook>',
        )
        zf.writestr(
            "xl/_rels/workbook.xml.rels",
            f'<?xml version="1.0" encoding="UTF-8"?><Relationships xmlns="{rel_ns}">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet1.xml"/>'
            "</Relationships>",
        )
        zf.writestr(
            "xl/worksheets/sheet1.xml",
            f'<?xml version="1.0" encoding="UTF-8"?><worksheet xmlns="{wb_ns}"><sheetData>{rows_xml}</sheetData></worksheet>',
        )

    with pytest.raises(ValueError, match="xlsx exceeds cell budget"):
        library._read_xlsx_sheets(sparse_xlsx)
    with pytest.raises(ValueError, match="xlsx exceeds cell budget"):
        library.parse_geneset_file(sparse_xlsx)

    # Uploading via HTTP must never OOM (auto-discovery catches candidate parse errors cleanly)
    base = tmp_path / "projects"
    base.mkdir()
    with _running_server(base) as (url, _):
        code, _, body = _http_req(
            f"{url}/api/library/upload?filename=sparse_3000.xlsx&id=sparse_up",
            method="POST",
            body=sparse_xlsx.read_bytes(),
            headers={"Content-Type": "application/octet-stream"},
        )
        assert code in (200, 400)
        if code == 200:
            assert json.loads(body)["resource"]["genesets"]["n_sets"] == 0


def test_de_stat_table_numeric_filtering_and_single_col_header(tmp_path):
    base = tmp_path / "projects"
    de_csv = tmp_path / "de_results.csv"
    de_csv.write_text(
        "gene,log2FoldChange,padj,stat\n"
        "YAP1,2.4,0.001,5.2\n"
        "WWTR1,-1.8,0.01,-3.9\n",
        encoding="utf-8",
    )
    assert library.parse_geneset_file(de_csv) == {}

    meta = library.add_resource(de_csv, base=base, rid="de_only")
    assert meta["kind"] != "gene_sets"
    assert meta["genesets"]["n_sets"] == 0
    assert any("ignored" in w for w in meta["genesets"]["warnings"])

    one_col = tmp_path / "single.csv"
    one_col.write_text("Symbol\nYAP1\n1234\nWWTR1\n-0.5\n", encoding="utf-8")
    assert library.parse_geneset_file(one_col) == {"single": ["YAP1", "WWTR1"]}


def test_zip_caps(tmp_path, monkeypatch):
    base = tmp_path / "projects"
    zpath = tmp_path / "three.zip"
    with zipfile.ZipFile(zpath, "w") as zf:
        for i in range(3):
            zf.writestr(f"f{i}.txt", "x" * 20)

    monkeypatch.setattr(library, "MAX_ZIP_FILES", 2)
    with pytest.raises(ValueError, match="too many files"):
        library.add_resource(zpath, base=base, rid="too_many")

    monkeypatch.setattr(library, "MAX_ZIP_FILES", 5000)
    monkeypatch.setattr(library, "MAX_ZIP_BYTES", 30)
    with pytest.raises(ValueError, match="exceeds"):
        library.add_resource(zpath, base=base, rid="too_big")


def test_symlinked_library_paths(tmp_path, make_symlink):
    base = tmp_path / "projects"
    gmt = tmp_path / "ok.gmt"
    gmt.write_text("S1\td\tYAP1\n", encoding="utf-8")
    library.add_resource(gmt, base=base, rid="real_res")
    rdir = base / "_library" / "real_res"
    outside = tmp_path / "outside"
    outside.mkdir()
    (outside / "secret.txt").write_text("secret", encoding="utf-8")

    (rdir / "genesets.gmt").unlink()
    make_symlink(rdir / "genesets.gmt", outside / "secret.txt")
    assert library.safe_gmt_file("real_res", base=base) is None

    shutil.rmtree(rdir / "files")
    make_symlink(rdir / "files", outside)
    assert library.safe_resource_file("real_res", "secret.txt", base=base) is None

    sym_res = base / "_library" / "sym_res"
    make_symlink(sym_res, outside)
    assert all(r["id"] != "sym_res" for r in library.list_resources(base=base))
    with pytest.raises(FileNotFoundError):
        library.get_resource("sym_res", base=base)

    # Symlinked _library root
    sym_base = tmp_path / "sym_projects"
    sym_base.mkdir()
    make_symlink(sym_base / "_library", outside)
    assert library.list_resources(base=sym_base) == []
    with pytest.raises(ValueError, match="symlink forbidden"):
        library.add_resource(gmt, base=sym_base, rid="blocked")


@pytest.mark.parametrize("winerror", [5, 32, 1314, None])
def test_resource_publication_only_retries_windows_locks(tmp_path, monkeypatch, winerror):
    source = tmp_path / "item.txt"
    source.write_text("original", encoding="utf-8")
    real_replace = os.replace
    attempts = []

    def locked_once(src, dst):
        attempts.append((src, dst))
        if len(attempts) == 1:
            error = PermissionError("denied")
            error.winerror = winerror
            raise error
        real_replace(src, dst)

    monkeypatch.setattr(os, "replace", locked_once)
    if winerror in (5, 32):
        library.add_resource(source, base=tmp_path, rid="locked")
        assert (tmp_path / "_library/locked/files/item.txt").read_text(encoding="utf-8") == "original"
        assert len(attempts) == 2 and attempts[0] == attempts[1]
    else:
        with pytest.raises(PermissionError):
            library.add_resource(source, base=tmp_path, rid="locked")
        assert len(attempts) == 1
        assert not (tmp_path / "_library/locked").exists()


def test_persistent_lock_restores_original_resource(tmp_path, monkeypatch):
    original = tmp_path / "original.txt"
    original.write_text("keep", encoding="utf-8")
    library.add_resource(original, base=tmp_path, rid="locked")
    replacement = tmp_path / "replacement.txt"
    replacement.write_text("new", encoding="utf-8")
    real_replace = os.replace
    attempts = []

    def locked_staging(src, dst):
        if Path(src).name.startswith(".staging-"):
            attempts.append(src)
            error = PermissionError("busy")
            error.winerror = 32
            raise error
        real_replace(src, dst)

    monkeypatch.setattr(os, "replace", locked_staging)
    with pytest.raises(PermissionError, match="busy"):
        library.add_resource(replacement, base=tmp_path, rid="locked", overwrite=True)
    assert len(attempts) == 5
    assert (tmp_path / "_library/locked/files/original.txt").read_text(encoding="utf-8") == "keep"
    assert [p.name for p in (tmp_path / "_library").iterdir()] == ["locked"]


def test_atomic_overwrite_and_add_files_rollback(tmp_path):
    base = tmp_path / "projects"
    gmt = tmp_path / "orig.gmt"
    gmt.write_text("OrigSet\td\tYAP1\tWWTR1\n", encoding="utf-8")
    library.add_resource(gmt, base=base, rid="keep_res", title="Original")
    library.update_resource("keep_res", base=base, readme="# Curated Keep\n")

    rdir = base / "_library" / "keep_res"
    orig_meta = (rdir / "meta.yaml").read_text(encoding="utf-8")
    orig_readme = (rdir / "README.md").read_text(encoding="utf-8")

    corrupt = tmp_path / "corrupt.zip"
    corrupt.write_bytes(b"not-a-zip")
    with pytest.raises(zipfile.BadZipFile):
        library.add_resource(corrupt, base=base, rid="keep_res", overwrite=True)

    assert (rdir / "meta.yaml").read_text(encoding="utf-8") == orig_meta
    assert (rdir / "README.md").read_text(encoding="utf-8") == orig_readme
    assert (rdir / "files" / "orig.gmt").is_file()
    assert not any(p.name.startswith((".staging-", ".backup-")) for p in (base / "_library").iterdir())

    # add_files fails atomically on a corrupt zip
    with pytest.raises(zipfile.BadZipFile):
        library.add_files("keep_res", corrupt, base=base)
    assert [f["path"] for f in library.get_resource("keep_res", base=base)["files"]] == ["orig.gmt"]


def test_add_files_preserves_symlink_target(tmp_path, make_symlink):
    base = tmp_path / "projects"
    source = tmp_path / "keep.txt"
    source.write_text("keep", encoding="utf-8")
    library.add_resource(source, base=base, rid="keep_res")
    rdir = base / "_library" / "keep_res"
    outside_file = tmp_path / "outside.txt"
    outside_file.write_text("do-not-overwrite", encoding="utf-8")
    make_symlink(rdir / "files" / "trap.txt", outside_file)
    inc = tmp_path / "trap.txt"
    inc.write_text("new-data", encoding="utf-8")
    with pytest.raises(ValueError, match="symlink forbidden"):
        library.add_files("keep_res", inc, base=base)
    assert outside_file.read_text(encoding="utf-8") == "do-not-overwrite"


def test_add_files_copy_loop_rollback_on_clash_and_error(tmp_path, monkeypatch):
    base = tmp_path / "projects"
    src_dir = tmp_path / "init_dir"
    (src_dir / "sub").mkdir(parents=True)
    (src_dir / "a.txt").write_text("original-a", encoding="utf-8")
    (src_dir / "sub" / "x.txt").write_text("original-x", encoding="utf-8")
    library.add_resource(src_dir, base=base, rid="clash_res", title="Clash")

    rdir = base / "_library" / "clash_res"
    orig_meta = (rdir / "meta.yaml").read_text(encoding="utf-8")

    # 1) File-vs-directory clash: zip contains updated a.txt and a file named "sub"
    clash_zip = tmp_path / "clash.zip"
    with zipfile.ZipFile(clash_zip, "w") as zf:
        zf.writestr("a.txt", "replaced-a")
        zf.writestr("sub", "file-named-sub")
    with pytest.raises(ValueError, match="path conflict"):
        library.add_files("clash_res", clash_zip, base=base)

    assert (rdir / "files" / "a.txt").read_text(encoding="utf-8") == "original-a"
    assert (rdir / "files" / "sub" / "x.txt").read_text(encoding="utf-8") == "original-x"
    assert (rdir / "meta.yaml").read_text(encoding="utf-8") == orig_meta
    assert not any(p.name.startswith((".staging-add-", ".backup-add-")) for p in (base / "_library").iterdir())

    # 2) Simulated OSError mid-copy loop rolls back already-copied files and created files
    rollback_zip = tmp_path / "rollback.zip"
    with zipfile.ZipFile(rollback_zip, "w") as zf:
        zf.writestr("a.txt", "overwrite-a")
        zf.writestr("new_file.txt", "new-content")

    real_copy2 = shutil.copy2
    calls = {"n": 0}

    def _flaky_copy2(src, dst, *args, **kwargs):
        if Path(dst).parent == (rdir / "files").resolve():
            calls["n"] += 1
            if calls["n"] == 2:
                raise OSError("simulated disk error")
        return real_copy2(src, dst, *args, **kwargs)

    monkeypatch.setattr(shutil, "copy2", _flaky_copy2)
    with pytest.raises(OSError, match="simulated disk error"):
        library.add_files("clash_res", rollback_zip, base=base)

    assert (rdir / "files" / "a.txt").read_text(encoding="utf-8") == "original-a"
    assert not (rdir / "files" / "new_file.txt").exists()
    assert (rdir / "meta.yaml").read_text(encoding="utf-8") == orig_meta


def test_get_resource_readonly_and_malformed_meta(tmp_path):
    base = tmp_path / "projects"
    root = _seed_memory_repo(tmp_path)
    gmt = tmp_path / "valid.gmt"
    gmt.write_text("ValidSet\td\tTP53\n", encoding="utf-8")
    library.add_resource(gmt, base=base, rid="valid_res", title="Valid")

    # Resource directory with files/ but no meta.yaml: get_resource must be strictly read-only
    no_meta = base / "_library" / "no_meta"
    (no_meta / "files").mkdir(parents=True)
    (no_meta / "files" / "a.txt").write_text("hello", encoding="utf-8")
    with pytest.raises(FileNotFoundError):
        library.get_resource("no_meta", base=base)
    assert not (no_meta / "meta.yaml").exists()
    assert not (no_meta / "README.md").exists()

    # Malformed meta.yaml + non-dict meta.yaml emit warnings without breaking listing or memory index
    bad_yaml = base / "_library" / "bad_yaml"
    bad_yaml.mkdir(parents=True)
    (bad_yaml / "meta.yaml").write_text("id: [unclosed\n", encoding="utf-8")
    non_dict = base / "_library" / "non_dict"
    non_dict.mkdir(parents=True)
    (non_dict / "meta.yaml").write_text("- list_instead_of_dict\n", encoding="utf-8")

    with pytest.warns(UserWarning):
        listed = library.list_resources(base=base)
    assert [r["id"] for r in listed] == ["valid_res"]


def test_refresh_traversal_and_comma_set_names(tmp_path):
    base = tmp_path / "projects"
    gmt = tmp_path / "commas.gmt"
    gmt.write_text("CD4 T, naive\td\tCCR7\tTCF7\nOtherSet\td\tCD8A\n", encoding="utf-8")
    library.add_resource(gmt, base=base, rid="comma_lib")

    with pytest.raises(ValueError):
        library.refresh_resource("comma_lib", base=base, geneset_file="../evil.gmt")
    with pytest.raises(ValueError):
        library.refresh_resource("comma_lib", base=base, geneset_file="/abs/evil.gmt")

    loaded = library.load_genesets("library:comma_lib/CD4 T, naive", base=base)
    assert loaded == {"CD4 T, naive": ["CCR7", "TCF7"]}


def test_provenance_and_labels_for_library_genesets(tmp_path):
    base = tmp_path / "_isolated_projects"
    gmt = tmp_path / "prov.gmt"
    gmt.write_text("ProvSet\td\tYAP1\tWWTR1\n", encoding="utf-8")
    library.add_resource(gmt, base=base, rid="prov_lib", title="Prov Title")

    proj = base / "proj_prov"
    proj.mkdir(parents=True)
    (proj / "project.json").write_text('{"topic":"Prov test"}', encoding="utf-8")

    rid = provenance.start_run(proj, seed=7)
    try:
        with provenance.dataset("GSE_TEST"):
            df_lib = enrich.to_net("library:prov_lib", base=base)
            df_gmt = enrich.to_net(gmt)
            assert len(df_lib) == 2 and len(df_gmt) == 2
        provenance.finish_run(proj)
    finally:
        provenance.finish_run(proj)
    rdir = proj / "results" / "runs" / rid

    inputs = [json.loads(line) for line in (rdir / "inputs.jsonl").read_text(encoding="utf-8").splitlines() if line.strip()]
    lib_in = next(rec for rec in inputs if rec.get("resource_id") == "prov_lib")
    assert lib_in["url"] == "library:prov_lib"
    assert lib_in["file"] == "genesets.json"
    orig_json_sha = provenance.sha256(base / "_library" / "prov_lib" / "genesets.json")
    assert lib_in["sha256"] == orig_json_sha
    assert any(rec["file"] == "prov.gmt" for rec in inputs)

    short_sha = orig_json_sha[:8]
    assert enrich.genesets_label("library:prov_lib", full=False, base=base) == "Prov Title gene sets"
    assert enrich.genesets_label("library:prov_lib", full=True, base=base) == f"library Prov Title ({short_sha})"
    assert draft._genesets_label("library:prov_lib", full=False) == "Prov Title gene sets"
    assert draft._genesets_label("hallmark", full=True) == "MSigDB Hallmark"

    # Mutate library resource AFTER the run; draft must still resolve the run's recorded sha256
    gmt2 = tmp_path / "prov_v2.gmt"
    gmt2.write_text("ProvSetV2\td\tPIEZO1\n", encoding="utf-8")
    library.add_resource(gmt2, base=base, rid="prov_lib", title="Prov Title", overwrite=True)
    new_sha = provenance.sha256(base / "_library" / "prov_lib" / "genesets.json")
    assert new_sha != orig_json_sha
    recorded_sha = draft._recorded_geneset_sha(proj, "library:prov_lib", dataset_id="GSE_TEST")
    assert recorded_sha == orig_json_sha
    assert draft._genesets_label("library:prov_lib", full=True, sha=recorded_sha) == f"library Prov Title ({short_sha})"


def test_http_version_sync_overwrite_corrupt_and_edge_errors(tmp_path):
    base = tmp_path / "projects"
    base.mkdir()
    gmt_bytes = b"InitSet\td\tYAP1\n"

    with _running_server(base) as (url, port):
        code, _, data = _http_req(
            f"{url}/api/library/upload?filename=init.gmt&id=ver_res&title=Init",
            method="POST",
            body=gmt_bytes,
            headers={"Content-Type": "application/octet-stream"},
        )
        assert code == 200
        library.update_resource("ver_res", base=base, readme="# Keep Original\n")

        # H1: /api/state version == /api/version version after library writes
        _, _, st_raw = _http_req(f"{url}/api/state")
        _, _, ver_raw = _http_req(f"{url}/api/version")
        assert json.loads(st_raw)["version"] == json.loads(ver_raw)["version"]

        # H2 + L2: overwrite=1 with corrupt zip returns 400 (not 502) and preserves original resource
        rdir = base / "_library" / "ver_res"
        orig_meta = (rdir / "meta.yaml").read_text(encoding="utf-8")
        orig_readme = (rdir / "README.md").read_text(encoding="utf-8")
        code, _, _ = _http_req(
            f"{url}/api/library/upload?filename=bad.zip&id=ver_res&overwrite=1",
            method="POST",
            body=b"corrupt-zip-bytes",
            headers={"Content-Type": "application/octet-stream"},
        )
        assert code == 400
        assert (rdir / "meta.yaml").read_text(encoding="utf-8") == orig_meta
        assert (rdir / "README.md").read_text(encoding="utf-8") == orig_readme

        # M2: GET /api/library/item on folder without meta.yaml returns 404 without writing files
        no_meta = base / "_library" / "no_meta_http"
        (no_meta / "files").mkdir(parents=True)
        (no_meta / "files" / "x.txt").write_text("x", encoding="utf-8")
        code, _, _ = _http_req(f"{url}/api/library/item?id=no_meta_http")
        assert code == 404
        assert not (no_meta / "meta.yaml").exists() and not (no_meta / "README.md").exists()

        # M3: malformed meta.yaml does not break GET /api/library
        bad_dir = base / "_library" / "broken_meta"
        bad_dir.mkdir(parents=True)
        (bad_dir / "meta.yaml").write_text("id: [broken\n", encoding="utf-8")
        with pytest.warns(UserWarning):
            code, _, data = _http_req(f"{url}/api/library")
        assert code == 200
        assert [r["id"] for r in json.loads(data)["resources"]] == ["ver_res"]

        # HTTP 400 upload edge cases
        for qs in (
            "filename=..",
            "filename=",
            "append=1&filename=a.txt",
            "append=1&id=ver_res&filename=a.txt&subdir=../escape",
        ):
            code, _, _ = _http_req(
                f"{url}/api/library/upload?{qs}",
                method="POST",
                body=b"abc",
                headers={"Content-Type": "application/octet-stream"},
            )
            assert code == 400

        # Incomplete upload body -> 400
        with socket.create_connection(("127.0.0.1", port), timeout=5) as sock:
            sock.sendall(
                f"POST /api/library/upload?filename=short.gmt HTTP/1.1\r\n"
                f"Host: 127.0.0.1:{port}\r\n"
                f"Content-Type: application/octet-stream\r\n"
                f"Content-Length: 100\r\n"
                f"Connection: close\r\n\r\n"
                f"short".encode("ascii")
            )
            sock.shutdown(socket.SHUT_WR)
            resp = sock.recv(4096).decode("latin-1", errors="replace")
        assert resp.startswith("HTTP/1.0 400") or resp.startswith("HTTP/1.1 400")

        # LOW-b: unrelated POST route raising OSError still returns 502 (not 400)
        def _boom(*args, **kwargs):
            raise OSError("unrelated IO failure")

        orig_accept = learn.accept
        learn.accept = _boom
        try:
            code, _, _ = _http_req(
                f"{url}/api/learn",
                method="POST",
                body=b'{"kind": "lesson", "id": "x", "action": "accept"}',
                headers={"Content-Type": "application/json"},
            )
            assert code == 502
        finally:
            learn.accept = orig_accept


def test_cli_bioflow_cli_module_and_error_exits(tmp_path):
    base = tmp_path / "projects"
    res = _run_cli("library", "list", "--base", str(base), env_base=base, module="bioflow.cli")
    assert "no resources in _library/" in res.stdout

    for bad_args in (
        ("library", "show", "missing_id", "--base", str(base)),
        ("library", "remove", "missing_id", "--base", str(base)),
        ("library", "add", str(tmp_path / "does_not_exist.zip"), "--base", str(base)),
    ):
        err = _run_cli(*bad_args, env_base=base, check=False)
        assert err.returncode != 0
