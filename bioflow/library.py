"""User Resource Library (资料库): curated gene sets, markers, reference papers, and protocols.

Resources live outside the tool repository under ``<base>/_library/<id>/``:

- ``meta.yaml``      metadata, file inventory, and gene-set summary (source of truth)
- ``files/``         original uploaded/extracted files (XLSX, GMT, PDF, DOCX, scripts, images)
- ``genesets.json``  parsed gene sets (when gene-set files are detected)
- ``genesets.gmt``   standard tab-delimited GMT for enrichment tools and export
- ``README.md``      editable Markdown notes
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import posixpath
import re
import shutil
import unicodedata
import xml.etree.ElementTree as ET
import zipfile
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

import yaml

from .project import default_base, slugify

LIB_DIR = "_library"
KINDS = ("gene_sets", "markers", "literature", "protocols", "reference", "other")
JUNK_NAMES = {"__MACOSX", ".DS_Store", "Thumbs.db", ".Rproj.user", ".Rhistory", ".git"}
MAX_ZIP_FILES = 5000
MAX_ZIP_BYTES = 2 * 1024 * 1024 * 1024  # 2 GB uncompressed cap

_ID_RE = re.compile(r"^[a-z0-9][a-z0-9_-]{0,79}$")
_COL_RE = re.compile(r"^([A-Za-z]+)")
_TZ = os.environ.get("BIOFLOW_TZ", "Asia/Shanghai")

_TERM_COLS = {
    "term", "set", "gene_set", "geneset", "pathway", "source",
    "gs_name", "category", "group", "signature", "module", "name",
}
_GENE_COLS = {
    "gene", "genes", "symbol", "gene_symbol", "genesymbol",
    "target", "feature", "marker", "hgnc_symbol", "gene_name",
}
_EMPTY_TOKENS = {"", "na", "n/a", "nan", "none", "null", "-"}


def _now() -> str:
    return datetime.now(ZoneInfo(_TZ)).strftime("%Y-%m-%d %H:%M")


def library_dir(base=None) -> Path:
    """Return the ``_library`` directory under ``base`` (or ``BIOFLOW_LIBRARY`` / ``default_base()``)."""
    if base is None and os.environ.get("BIOFLOW_LIBRARY"):
        return Path(os.environ["BIOFLOW_LIBRARY"])
    return Path(base or default_base()) / LIB_DIR


def validate_id(rid: str) -> str:
    """Validate a resource ID (lowercase alphanumeric, ``_``, ``-``, 1-80 chars)."""
    s = str(rid or "").strip()
    if not _ID_RE.fullmatch(s):
        raise ValueError(f"invalid resource id {rid!r}: use 1-80 lowercase letters, digits, '_' or '-'")
    return s


def make_id(name: str) -> str:
    """Derive a valid resource ID from a filename, folder name, or title."""
    s = slugify(str(name or ""))
    ascii_only = re.sub(r"[^a-z0-9_-]+", "_", s.lower()).strip("_-")
    cand = ascii_only[:80] or "resource"
    if not cand[0].isalnum():
        cand = "r_" + cand[:78]
    return validate_id(cand)


def _safe_library_root(base=None, *, create: bool = False) -> Path | None:
    root = library_dir(base)
    if root.is_symlink():
        return None
    if not root.exists():
        if not create:
            return None
        root.mkdir(parents=True, exist_ok=True)
    if not root.is_dir():
        return None
    try:
        res = root.resolve(strict=True)
    except OSError:
        return None
    if res != root.resolve():
        return None
    return res


def _safe_resource_dir(base, rid: str) -> Path:
    rid = validate_id(rid)
    root = _safe_library_root(base, create=False)
    if root is None:
        raise FileNotFoundError(f"resource {rid!r} not found")
    cand = root / rid
    if cand.is_symlink() or not cand.exists() or not cand.is_dir():
        raise FileNotFoundError(f"resource {rid!r} not found")
    res = cand.resolve(strict=True)
    if res.parent != root or res != cand.resolve():
        raise ValueError(f"invalid resource path for {rid!r}")
    return res


def safe_resource_file(rid: str, relpath: str, *, base=None) -> Path | None:
    """Resolve ``files/<relpath>`` inside a resource only when no component is a symlink or escapes."""
    if not relpath or "\\" in relpath or "\x00" in relpath:
        return None
    rel = str(relpath).strip("/")
    if not rel:
        return None
    parts = rel.split("/")
    if any(p in ("", ".", "..") for p in parts):
        return None
    try:
        rdir = _safe_resource_dir(base, rid)
    except (FileNotFoundError, ValueError):
        return None
    fdir = rdir / "files"
    if fdir.is_symlink() or not fdir.is_dir():
        return None
    try:
        fdir_res = fdir.resolve(strict=True)
    except OSError:
        return None
    cur = fdir_res
    for part in parts:
        cur = cur / part
        if cur.is_symlink():
            return None
    try:
        fp = cur.resolve(strict=True)
    except OSError:
        return None
    if not fp.is_file() or not fp.is_relative_to(fdir_res):
        return None
    return fp


def safe_gmt_file(rid: str, *, base=None) -> Path | None:
    """Resolve ``genesets.gmt`` inside a resource safely (no symlinks)."""
    try:
        rdir = _safe_resource_dir(base, rid)
    except (FileNotFoundError, ValueError):
        return None
    cand = rdir / "genesets.gmt"
    if cand.is_symlink():
        return None
    try:
        fp = cand.resolve(strict=True)
    except OSError:
        return None
    if fp.parent != rdir or not fp.is_file():
        return None
    return fp


def _decode_zip_name(info: zipfile.ZipInfo) -> str:
    """Decode macOS/Windows ZIP filenames safely and normalize Unicode to NFC."""
    raw = info.filename
    if not (info.flag_bits & 0x800):
        try:
            raw = raw.encode("cp437").decode("utf-8")
        except UnicodeDecodeError:
            try:
                raw = raw.encode("cp437").decode("gbk")
            except UnicodeDecodeError:
                pass
    return unicodedata.normalize("NFC", raw)


def _is_junk_parts(parts: tuple[str, ...] | list[str]) -> bool:
    return any(p in JUNK_NAMES or p.startswith("._") for p in parts)


def _extract_zip_safe(zip_path: Path, dst_dir: Path) -> int:
    """Extract a ZIP archive safely into ``dst_dir``, stripping macOS junk and wrapper dirs."""
    dst_dir.mkdir(parents=True, exist_ok=True)
    dst_res = dst_dir.resolve(strict=True)
    entries: list[tuple[zipfile.ZipInfo, list[str]]] = []
    declared_bytes = 0

    with zipfile.ZipFile(zip_path, "r") as zf:
        for info in zf.infolist():
            if info.is_dir():
                continue
            if ((info.external_attr >> 16) & 0o170000) == 0o120000:
                raise ValueError(f"symlink entry forbidden in zip: {info.filename}")
            name = _decode_zip_name(info).replace("\\", "/")
            if name.startswith("/") or "\x00" in name:
                raise ValueError(f"unsafe path in zip: {name}")
            parts = [p for p in name.split("/") if p not in ("", ".")]
            if not parts:
                continue
            if any(p == ".." or ":" in p for p in parts):
                raise ValueError(f"path traversal forbidden in zip: {name}")
            if _is_junk_parts(parts):
                continue
            declared_bytes += max(0, int(info.file_size))
            if len(entries) + 1 > MAX_ZIP_FILES:
                raise ValueError(f"zip contains too many files (max {MAX_ZIP_FILES})")
            if declared_bytes > MAX_ZIP_BYTES:
                raise ValueError(f"zip uncompressed size exceeds {MAX_ZIP_BYTES} bytes")
            entries.append((info, parts))

        if not entries:
            raise ValueError("zip archive contains no usable files")

        top_dirs = {p[0] for _, p in entries if len(p) >= 2}
        if len(top_dirs) == 1 and all(len(p) >= 2 for _, p in entries):
            entries = [(info, p[1:]) for info, p in entries]

        written_total = 0
        for info, parts in entries:
            target = dst_res.joinpath(*parts)
            if not target.resolve().is_relative_to(dst_res):
                raise ValueError(f"zip entry escapes destination: {'/'.join(parts)}")
            target.parent.mkdir(parents=True, exist_ok=True)
            with zf.open(info, "r") as src, open(target, "wb") as out:
                while True:
                    chunk = src.read(1024 * 1024)
                    if not chunk:
                        break
                    written_total += len(chunk)
                    if written_total > MAX_ZIP_BYTES:
                        raise ValueError(f"zip extracted bytes exceed {MAX_ZIP_BYTES} bytes")
                    out.write(chunk)
        return len(entries)


def _col_idx(ref: str) -> int:
    m = _COL_RE.match(ref or "")
    if not m:
        return -1
    idx = 0
    for ch in m.group(1).upper():
        idx = idx * 26 + (ord(ch) - ord("A") + 1)
    return idx - 1


def _local_tag(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def _read_xlsx_sheets(path: Path) -> list[tuple[str, list[list[str]]]]:
    """Read all sheets from an ``.xlsx`` file using stdlib ``zipfile`` + ``ElementTree``."""
    with zipfile.ZipFile(path, "r") as zf:
        names = set(zf.namelist())
        shared: list[str] = []
        if "xl/sharedStrings.xml" in names:
            ss_root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in ss_root:
                if _local_tag(si.tag) != "si":
                    continue
                parts = [el.text or "" for el in si.iter() if _local_tag(el.tag) == "t"]
                shared.append("".join(parts))

        rels: dict[str, str] = {}
        if "xl/_rels/workbook.xml.rels" in names:
            rel_root = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
            for rel in rel_root:
                rid = rel.attrib.get("Id")
                target = rel.attrib.get("Target", "")
                if rid and target:
                    target = target.lstrip("/")
                    if not target.startswith("xl/"):
                        target = posixpath.normpath(posixpath.join("xl", target))
                    rels[rid] = target

        wb_root = ET.fromstring(zf.read("xl/workbook.xml"))
        sheet_specs: list[tuple[str, str]] = []
        for el in wb_root.iter():
            if _local_tag(el.tag) != "sheet":
                continue
            sname = el.attrib.get("name") or f"Sheet{len(sheet_specs) + 1}"
            rid = None
            for k, v in el.attrib.items():
                if _local_tag(k) == "id":
                    rid = v
                    break
            target = rels.get(rid or "")
            if not target:
                cand = f"xl/worksheets/sheet{len(sheet_specs) + 1}.xml"
                if cand in names:
                    target = cand
            if target and target in names:
                sheet_specs.append((sname, target))

        out: list[tuple[str, list[list[str]]]] = []
        for sname, spath in sheet_specs:
            s_root = ET.fromstring(zf.read(spath))
            rows: list[list[str]] = []
            for row_el in s_root.iter():
                if _local_tag(row_el.tag) != "row":
                    continue
                cells: dict[int, str] = {}
                max_col = -1
                seq_col = 0
                for c_el in row_el:
                    if _local_tag(c_el.tag) != "c":
                        continue
                    c_ref = c_el.attrib.get("r", "")
                    idx = _col_idx(c_ref) if c_ref else seq_col
                    if idx < 0:
                        idx = seq_col
                    seq_col = idx + 1
                    ctype = c_el.attrib.get("t", "")
                    val = ""
                    if ctype == "inlineStr":
                        val = "".join(t.text or "" for t in c_el.iter() if _local_tag(t.tag) == "t")
                    else:
                        v_el = next((ch for ch in c_el if _local_tag(ch.tag) == "v"), None)
                        raw_v = (v_el.text or "") if v_el is not None else ""
                        if ctype == "s" and raw_v != "":
                            try:
                                val = shared[int(raw_v)]
                            except (ValueError, IndexError):
                                val = raw_v
                        else:
                            val = raw_v
                    cells[idx] = val.strip()
                    if idx > max_col:
                        max_col = idx
                if max_col >= 0:
                    row_vals = [cells.get(i, "") for i in range(max_col + 1)]
                    if any(v != "" for v in row_vals):
                        rows.append(row_vals)
            out.append((sname, rows))
        return out


def _clean_gene_list(genes: list[str]) -> list[str]:
    out: list[str] = []
    seen: set[str] = set()
    for raw in genes:
        g = str(raw or "").strip()
        if g.lower() in _EMPTY_TOKENS:
            continue
        if g not in seen:
            seen.add(g)
            out.append(g)
    return out


def _looks_like_long_table(rows: list[list[str]]) -> tuple[int, int] | None:
    if not rows:
        return None
    hdr = [c.strip().lower().replace("-", "_").replace(" ", "_") for c in rows[0]]
    term_idx = next((i for i, h in enumerate(hdr) if h in _TERM_COLS), None)
    gene_idx = next((i for i, h in enumerate(hdr) if h in _GENE_COLS), None)
    if term_idx is not None and gene_idx is not None and term_idx != gene_idx:
        return term_idx, gene_idx
    return None


def _trim_banner(rows: list[list[str]]) -> list[list[str]]:
    if len(rows) >= 2:
        non_empty_0 = [c for c in rows[0] if c.strip()]
        non_empty_1 = [c for c in rows[1] if c.strip()]
        if len(non_empty_0) == 1 and len(non_empty_1) >= 2:
            return rows[1:]
    return rows


def _rows_to_genesets(rows: list[list[str]], fallback_name: str) -> dict[str, list[str]]:
    rows = _trim_banner([r for r in rows if any(str(c).strip() for c in r)])
    if not rows:
        return {}

    long_cols = _looks_like_long_table(rows)
    if long_cols is not None:
        t_col, g_col = long_cols
        sets: dict[str, list[str]] = {}
        for r in rows[1:]:
            t = r[t_col].strip() if t_col < len(r) else ""
            g = r[g_col].strip() if g_col < len(r) else ""
            if t and g.lower() not in _EMPTY_TOKENS:
                sets.setdefault(t, []).append(g)
        return {k: cleaned for k, v in sets.items() if (cleaned := _clean_gene_list(v))}

    non_empty_cols = max((len([c for c in r if c.strip()]) for r in rows), default=0)
    if non_empty_cols <= 1:
        col0 = [r[0].strip() if r else "" for r in rows]
        col0 = [c for c in col0 if c]
        if not col0:
            return {}
        head = col0[0]
        if " " in head or any(k in head.lower() for k in ("gene", "set", "marker", "related", "signature")):
            tname = head
            genes = col0[1:]
        else:
            tname = fallback_name
            genes = col0
        cleaned = _clean_gene_list(genes)
        return {tname: cleaned} if cleaned else {}

    # Wide multi-column table: each header cell is a set name, column cells below are genes
    hdr = rows[0]
    sets = {}
    for ci, col_name in enumerate(hdr):
        tname = col_name.strip()
        if not tname or tname.lower() in _EMPTY_TOKENS:
            continue
        col_genes = [r[ci].strip() if ci < len(r) else "" for r in rows[1:]]
        cleaned = _clean_gene_list(col_genes)
        if cleaned:
            sets[tname] = cleaned
    return sets


def _parse_gmt(path: Path) -> dict[str, list[str]]:
    sets: dict[str, list[str]] = {}
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        term = parts[0].strip()
        if not term:
            continue
        cleaned = _clean_gene_list(parts[2:])
        if cleaned:
            if term in sets:
                sets[term] = _clean_gene_list(sets[term] + cleaned)
            else:
                sets[term] = cleaned
    return sets


def _parse_delimited(path: Path, delimiter: str) -> dict[str, list[str]]:
    with path.open(encoding="utf-8-sig", errors="replace", newline="") as fh:
        rows = [[c.strip() for c in r] for r in csv.reader(fh, delimiter=delimiter)]
    return _rows_to_genesets(rows, path.stem)


def _xlsx_to_genesets(path: Path) -> dict[str, list[str]]:
    sheets = [(name, rows) for name, rows in _read_xlsx_sheets(path) if rows]
    if not sheets:
        return {}
    for name, rows in sheets:
        if name.strip().lower() == "all":
            parsed = _rows_to_genesets(rows, name)
            if parsed:
                return parsed
    first_name, first_rows = sheets[0]
    trimmed0 = _trim_banner(first_rows)
    if _looks_like_long_table(trimmed0) is not None:
        return _rows_to_genesets(trimmed0, first_name)

    merged: dict[str, list[str]] = {}
    for name, rows in sheets:
        parsed = _rows_to_genesets(rows, name or path.stem)
        for k, gs in parsed.items():
            if k in merged:
                merged[k] = _clean_gene_list(merged[k] + gs)
            else:
                merged[k] = gs
    return merged


def parse_geneset_file(path: str | Path) -> dict[str, list[str]]:
    """Parse ``.gmt``, ``.xlsx``, ``.csv``, or ``.tsv`` into ``{set_name: [genes]}``."""
    p = Path(path)
    ext = p.suffix.lower()
    if ext == ".gmt":
        return _parse_gmt(p)
    if ext == ".csv":
        return _parse_delimited(p, ",")
    if ext in (".tsv", ".txt"):
        return _parse_delimited(p, "\t")
    if ext == ".xlsx":
        return _xlsx_to_genesets(p)
    raise ValueError(f"unsupported gene-set file format: {p.name}")


def _discover_genesets(files_dir: Path, explicit_rel: str | None = None) -> tuple[str, dict[str, list[str]]]:
    if explicit_rel:
        target = files_dir / explicit_rel
        if not target.is_file():
            raise FileNotFoundError(f"geneset file not found: {explicit_rel}")
        return explicit_rel.replace("\\", "/"), parse_geneset_file(target)

    exts = (".gmt", ".xlsx", ".csv", ".tsv")
    all_cands = [
        p for p in sorted(files_dir.rglob("*"))
        if p.is_file() and not p.is_symlink() and p.suffix.lower() in exts
        and not _is_junk_parts(p.relative_to(files_dir).parts)
    ]
    if not all_cands:
        return "", {}

    # Prefer top-level files first (e.g. a master summary workbook or GMT at depth 0)
    top_cands = [p for p in all_cands if len(p.relative_to(files_dir).parts) == 1]
    for pool in (top_cands, all_cands):
        gmt_files = [p for p in pool if p.suffix.lower() == ".gmt"]
        if gmt_files:
            merged: dict[str, list[str]] = {}
            used: list[str] = []
            for gf in gmt_files:
                parsed = parse_geneset_file(gf)
                if parsed:
                    used.append(gf.relative_to(files_dir).as_posix())
                    for k, gs in parsed.items():
                        merged[k] = _clean_gene_list(merged.get(k, []) + gs)
            if merged:
                return (", ".join(used) if len(used) > 1 else used[0]), merged

        for cand in pool:
            if cand.suffix.lower() == ".gmt":
                continue
            try:
                parsed = parse_geneset_file(cand)
            except Exception:  # noqa: BLE001
                continue
            if parsed:
                return cand.relative_to(files_dir).as_posix(), parsed
    return "", {}


def _file_role(p: Path, geneset_src: str) -> str:
    rel = p.as_posix()
    if geneset_src and rel in {s.strip() for s in geneset_src.split(",")}:
        return "geneset_table"
    ext = p.suffix.lower()
    if ext == ".gmt":
        return "gmt"
    if ext in (".xlsx", ".xls", ".csv", ".tsv"):
        return "table"
    if ext == ".pdf":
        return "literature_pdf"
    if ext in (".docx", ".doc"):
        return "supplement_doc"
    if ext in (".r", ".py", ".sh", ".ipynb", ".rproj"):
        return "script"
    if ext in (".png", ".jpg", ".jpeg", ".tif", ".tiff", ".svg"):
        return "image"
    if ext in (".md", ".txt", ".yaml", ".yml", ".json"):
        return "doc"
    return "other"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _infer_organism(genesets: dict[str, list[str]], files: list[Path]) -> str:
    for f in files:
        n = f.name
        if ".Hs." in n or ".hs." in n or "human" in n.lower():
            return "Homo sapiens"
        if ".Mm." in n or ".mm." in n or "mouse" in n.lower():
            return "Mus musculus"
    sample: list[str] = []
    for gs in genesets.values():
        sample.extend(gs[:50])
        if len(sample) >= 200:
            break
    if not sample:
        return ""
    alpha = [g for g in sample if any(ch.isalpha() for ch in g)]
    if not alpha:
        return ""
    upper_frac = sum(g == g.upper() for g in alpha) / len(alpha)
    title_frac = sum(len(g) >= 2 and g[0].isupper() and g[1:] == g[1:].lower() for g in alpha) / len(alpha)
    if upper_frac >= 0.8:
        return "Homo sapiens"
    if title_frac >= 0.6:
        return "Mus musculus"
    return ""


def _infer_kind(genesets: dict[str, list[str]], files_meta: list[dict]) -> str:
    if genesets:
        return "gene_sets"
    exts = {f["ext"] for f in files_meta}
    if ".pdf" in exts:
        return "literature"
    if exts & {".r", ".py", ".sh", ".ipynb"}:
        return "protocols"
    return "reference"


def _write_geneset_outputs(rdir: Path, rid: str, organism: str, source_file: str,
                           genesets: dict[str, list[str]]) -> dict:
    json_f = rdir / "genesets.json"
    gmt_f = rdir / "genesets.gmt"
    if not genesets:
        for stale in (json_f, gmt_f):
            if stale.exists() and not stale.is_symlink():
                stale.unlink()
        return {"source_file": "", "n_sets": 0, "n_unique_genes": 0, "total_entries": 0, "sets": []}

    payload = {
        "resource_id": rid,
        "source_file": source_file,
        "organism": organism,
        "sets": genesets,
    }
    json_f.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")

    desc = f"{rid}:{source_file}" if source_file else rid
    gmt_lines = [f"{name}\t{desc}\t" + "\t".join(genes) for name, genes in genesets.items()]
    gmt_f.write_text("\n".join(gmt_lines) + "\n", encoding="utf-8")

    uniq = {g for gs in genesets.values() for g in gs}
    return {
        "source_file": source_file,
        "n_sets": len(genesets),
        "n_unique_genes": len(uniq),
        "total_entries": sum(len(gs) for gs in genesets.values()),
        "sets": [
            {"name": name, "n_genes": len(genes), "preview": genes[:12]}
            for name, genes in genesets.items()
        ],
    }


def _default_readme(meta: dict) -> str:
    lines = [f"# {meta['title']}", ""]
    if meta.get("description"):
        lines += [meta["description"], ""]
    gs = meta.get("genesets") or {}
    if gs.get("n_sets"):
        lines += [
            "## Gene sets",
            "",
            f"- Source table: `{gs.get('source_file', '')}`",
            f"- Sets: **{gs['n_sets']}** · Unique genes: **{gs['n_unique_genes']:,}**",
            "",
            "| Set | Genes | Sample |",
            "| --- | ---: | --- |",
        ]
        for s in gs.get("sets") or []:
            lines.append(f"| {s['name']} | {s['n_genes']} | {', '.join(s.get('preview', [])[:6])} |")
        lines += [
            "",
            "## Use in BioFlow",
            "",
            "```yaml",
            "enrichment:",
            f"  gene_sets: library:{meta['id']}",
            "```",
            "",
        ]
    return "\n".join(lines)


def _refresh_memory_if_exists(base=None) -> None:
    try:
        from . import memory
        if memory.default_db_path().exists():
            memory.build_index(base=base or default_base())
    except Exception:  # noqa: BLE001
        pass


def _usage_snippets(rid: str, first_set: str = "") -> dict:
    ex_set = first_set or "<SetName>"
    return {
        "plan_yaml": f'enrichment:\n  gene_sets: "library:{rid}"',
        "python": f'from bioflow import library\nsets = library.load_genesets("{rid}")',
        "gsea": f'methods.run("gsea_prerank", adata, project, gene_sets="library:{rid}")',
        "single_set": f'library:{rid}/{ex_set}',
    }


def _read_meta(rdir: Path) -> dict:
    mf = rdir / "meta.yaml"
    if not mf.exists():
        return {}
    return yaml.safe_load(mf.read_text(encoding="utf-8")) or {}


def refresh_resource(
    rid: str,
    *,
    base=None,
    title: str | None = None,
    kind: str | None = None,
    organism: str | None = None,
    tags: list[str] | None = None,
    description: str | None = None,
    source: str | None = None,
    geneset_file: str | None = None,
    readme: str | None = None,
) -> dict:
    """Scan ``_library/<rid>/files/``, extract gene sets, and rebuild ``meta.yaml`` / ``genesets.*``."""
    rdir = _safe_resource_dir(base, rid)
    fdir = rdir / "files"
    if not fdir.is_dir() or fdir.is_symlink():
        raise FileNotFoundError(f"files/ missing in resource {rid!r}")

    existing = _read_meta(rdir)
    gs_source, genesets = _discover_genesets(fdir, explicit_rel=geneset_file)

    disk_files = [
        p for p in sorted(fdir.rglob("*"))
        if p.is_file() and not p.is_symlink() and not _is_junk_parts(p.relative_to(fdir).parts)
    ]
    files_meta = []
    total_bytes = 0
    for fp in disk_files:
        rel = fp.relative_to(fdir)
        sz = fp.stat().st_size
        total_bytes += sz
        files_meta.append({
            "path": rel.as_posix(),
            "bytes": sz,
            "ext": fp.suffix.lower(),
            "role": _file_role(rel, gs_source),
            "sha256": _sha256(fp),
        })

    resolved_org = organism if organism is not None else (existing.get("organism") or _infer_organism(genesets, disk_files))
    resolved_kind = kind if kind is not None else (existing.get("kind") or _infer_kind(genesets, files_meta))
    if resolved_kind not in KINDS:
        raise ValueError(f"kind must be one of {KINDS}")
    resolved_title = title if title is not None else (existing.get("title") or rid)
    resolved_tags = list(tags) if tags is not None else list(existing.get("tags") or [])
    resolved_desc = description if description is not None else (existing.get("description") or "")
    resolved_src = source if source is not None else (existing.get("source") or "")

    gs_summary = _write_geneset_outputs(rdir, rid, resolved_org, gs_source, genesets)
    now_str = _now()
    meta = {
        "id": rid,
        "title": resolved_title,
        "kind": resolved_kind,
        "organism": resolved_org,
        "tags": resolved_tags,
        "description": resolved_desc,
        "source": resolved_src,
        "created": existing.get("created") or now_str,
        "updated": now_str,
        "n_files": len(files_meta),
        "total_bytes": total_bytes,
        "genesets": gs_summary,
        "files": files_meta,
    }
    (rdir / "meta.yaml").write_text(
        yaml.safe_dump(meta, sort_keys=False, allow_unicode=True, width=100),
        encoding="utf-8",
    )
    readme_f = rdir / "README.md"
    if readme is not None:
        readme_f.write_text(readme, encoding="utf-8")
    elif not readme_f.exists():
        readme_f.write_text(_default_readme(meta), encoding="utf-8")

    _refresh_memory_if_exists(base)
    return meta


def add_resource(
    source_path: str | Path,
    *,
    base=None,
    rid: str | None = None,
    title: str | None = None,
    kind: str | None = None,
    organism: str | None = None,
    tags: list[str] | None = None,
    description: str = "",
    geneset_file: str | None = None,
    overwrite: bool = False,
    source_name: str | None = None,
) -> dict:
    """Import a ``.zip`` archive, folder, or single file into ``<base>/_library/<id>/``."""
    src = Path(source_path)
    if not src.exists():
        raise FileNotFoundError(f"source not found: {src}")
    display_src = source_name or src.name
    stem = Path(display_src).stem if src.is_file() else src.name
    res_id = validate_id(rid) if rid else make_id(title or stem)

    root = _safe_library_root(base, create=True)
    if root is None:
        raise ValueError("invalid library directory (symlink forbidden)")
    rdir = root / res_id
    if rdir.exists():
        if not overwrite:
            raise FileExistsError(f"resource {res_id!r} already exists (pass overwrite=True to replace)")
        if rdir.is_symlink() or rdir.resolve().parent != root:
            raise ValueError(f"unsafe target resource directory: {rdir}")
        shutil.rmtree(rdir)

    fdir = rdir / "files"
    fdir.mkdir(parents=True, exist_ok=True)
    try:
        if src.is_file() and src.suffix.lower() == ".zip":
            _extract_zip_safe(src, fdir)
        elif src.is_dir():
            for fp in sorted(src.rglob("*")):
                if fp.is_symlink() or not fp.is_file():
                    continue
                rel = fp.relative_to(src)
                if _is_junk_parts(rel.parts):
                    continue
                dst = fdir / rel
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(fp, dst)
        elif src.is_file():
            dst_name = Path(display_src).name
            shutil.copy2(src, fdir / dst_name)
        else:
            raise ValueError(f"unsupported source: {src}")

        return refresh_resource(
            res_id,
            base=base,
            title=title or stem,
            kind=kind,
            organism=organism,
            tags=tags,
            description=description,
            source=display_src,
            geneset_file=geneset_file,
        )
    except Exception:
        shutil.rmtree(rdir, ignore_errors=True)
        raise


def add_files(
    rid: str,
    paths: str | Path | list[str | Path],
    *,
    base=None,
    subdir: str = "",
    source_names: list[str] | None = None,
) -> dict:
    """Append additional file(s) or ``.zip`` contents into an existing resource's ``files/``."""
    rdir = _safe_resource_dir(base, rid)
    fdir = (rdir / "files").resolve(strict=True)
    clean_sub = str(subdir or "").strip("/\\")
    if clean_sub:
        if "\\" in clean_sub or "\x00" in clean_sub or any(p in ("", ".", "..") for p in clean_sub.split("/")):
            raise ValueError(f"invalid subdir {subdir!r}")
        target_root = fdir / clean_sub
        if not target_root.resolve().is_relative_to(fdir):
            raise ValueError(f"invalid subdir {subdir!r}")
        target_root.mkdir(parents=True, exist_ok=True)
    else:
        target_root = fdir

    items = [paths] if isinstance(paths, (str, Path)) else list(paths)
    for idx, p in enumerate(items):
        src = Path(p)
        if not src.exists() or not src.is_file():
            raise FileNotFoundError(f"file not found: {src}")
        name = Path(source_names[idx]).name if source_names and idx < len(source_names) else src.name
        if src.suffix.lower() == ".zip" or name.lower().endswith(".zip"):
            _extract_zip_safe(src, target_root)
        else:
            shutil.copy2(src, target_root / name)
    return refresh_resource(rid, base=base)


def update_resource(
    rid: str,
    *,
    base=None,
    title: str | None = None,
    kind: str | None = None,
    organism: str | None = None,
    tags: list[str] | None = None,
    description: str | None = None,
    readme: str | None = None,
) -> dict:
    """Update editable metadata and/or ``README.md`` without re-hashing ``files/``."""
    rdir = _safe_resource_dir(base, rid)
    meta = _read_meta(rdir)
    if not meta:
        meta = refresh_resource(rid, base=base)
    if title is not None:
        meta["title"] = str(title).strip() or rid
    if kind is not None:
        if kind not in KINDS:
            raise ValueError(f"kind must be one of {KINDS}")
        meta["kind"] = kind
    if organism is not None:
        meta["organism"] = str(organism).strip()
    if tags is not None:
        meta["tags"] = [str(t).strip() for t in tags if str(t).strip()]
    if description is not None:
        meta["description"] = str(description)
    meta["updated"] = _now()
    (rdir / "meta.yaml").write_text(
        yaml.safe_dump(meta, sort_keys=False, allow_unicode=True, width=100),
        encoding="utf-8",
    )
    if readme is not None:
        (rdir / "README.md").write_text(readme, encoding="utf-8")
    _refresh_memory_if_exists(base)
    return meta


def delete_resource(rid: str, *, base=None) -> bool:
    """Remove a resource directory permanently from ``_library/``."""
    rdir = _safe_resource_dir(base, rid)
    shutil.rmtree(rdir)
    _refresh_memory_if_exists(base)
    return True


def list_resources(base=None, *, kind: str | None = None, tag: str | None = None) -> list[dict]:
    """List all resources in ``_library/``, sorted newest-updated first."""
    root = _safe_library_root(base, create=False)
    if root is None:
        return []
    out: list[dict] = []
    for d in sorted(root.iterdir()):
        if d.is_symlink() or not d.is_dir() or d.name.startswith((".", "_")):
            continue
        if not _ID_RE.fullmatch(d.name):
            continue
        meta = _read_meta(d)
        if not meta:
            continue
        if kind and meta.get("kind") != kind:
            continue
        if tag and tag not in (meta.get("tags") or []):
            continue
        out.append(meta)
    out.sort(key=lambda m: (m.get("updated") or "", m.get("id") or ""), reverse=True)
    return out


def get_resource(rid: str, *, base=None) -> dict:
    """Return full metadata, README content, and usage snippets for one resource."""
    rdir = _safe_resource_dir(base, rid)
    meta = _read_meta(rdir)
    if not meta:
        meta = refresh_resource(rid, base=base)
    rf = rdir / "README.md"
    readme = rf.read_text(encoding="utf-8") if rf.exists() and not rf.is_symlink() else ""
    sets = (meta.get("genesets") or {}).get("sets") or []
    first_set = sets[0]["name"] if sets else ""
    out = dict(meta)
    out["readme"] = readme
    out["has_gmt"] = safe_gmt_file(rid, base=base) is not None
    out["usage"] = _usage_snippets(rid, first_set)
    return out


def _parse_ref(ref: str) -> tuple[str, list[str]]:
    s = str(ref or "").strip()
    for prefix in ("library:", "lib:"):
        if s.startswith(prefix):
            s = s[len(prefix):]
            break
    if "/" in s:
        rid, raw_sets = s.split("/", 1)
        wanted = [x.strip() for x in raw_sets.split(",") if x.strip()]
        return validate_id(rid), wanted
    return validate_id(s), []


def load_genesets(ref: str, *, base=None) -> dict[str, list[str]]:
    """Load gene sets for ``<id>``, ``library:<id>``, or ``library:<id>/<set1,set2>``."""
    rid, wanted = _parse_ref(ref)
    rdir = _safe_resource_dir(base, rid)
    jf = rdir / "genesets.json"
    sets: dict[str, list[str]]
    if jf.exists() and not jf.is_symlink():
        data = json.loads(jf.read_text(encoding="utf-8"))
        sets = {str(k): list(v) for k, v in (data.get("sets") or {}).items()}
    else:
        gmt = safe_gmt_file(rid, base=base)
        if gmt is None:
            raise FileNotFoundError(f"resource {rid!r} has no parsed gene sets")
        sets = _parse_gmt(gmt)
    if not sets:
        raise ValueError(f"resource {rid!r} contains no gene sets")
    if wanted:
        missing = [w for w in wanted if w not in sets]
        if missing:
            raise KeyError(f"gene set(s) {missing} not in {rid!r}; available: {list(sets)}")
        return {w: sets[w] for w in wanted}
    return sets


def get_geneset(rid: str, set_name: str, *, base=None) -> list[str]:
    """Return the ordered list of genes in a single named gene set."""
    sets = load_genesets(rid, base=base)
    if set_name not in sets:
        raise KeyError(f"gene set {set_name!r} not in {rid!r}; available: {list(sets)}")
    return sets[set_name]


def search_genes(query: str, *, base=None, rid: str | None = None, limit: int = 50) -> list[dict]:
    """Search across gene symbols, gene-set names, resource metadata, and file names."""
    q = str(query or "").strip()
    if not q:
        return []
    ql = q.lower()
    resources = [get_resource(rid, base=base)] if rid else list_resources(base=base)
    hits: list[dict] = []

    for res in resources:
        r_id = res["id"]
        r_title = res.get("title") or r_id
        r_kind = res.get("kind") or "other"
        has_sets = (res.get("genesets") or {}).get("n_sets", 0) > 0
        if has_sets:
            try:
                sets = load_genesets(r_id, base=base)
            except (FileNotFoundError, ValueError, KeyError):
                sets = {}
            for sname, genes in sets.items():
                exact = [g for g in genes if g.lower() == ql]
                partial = [g for g in genes if ql in g.lower() and g.lower() != ql] if not exact else []
                name_hit = ql in sname.lower()
                if exact or partial or name_hit:
                    matched = (exact + partial)[:20]
                    mtype = "gene_exact" if exact else ("set_name" if name_hit else "gene_partial")
                    hits.append({
                        "resource_id": r_id,
                        "resource_title": r_title,
                        "kind": r_kind,
                        "set_name": sname,
                        "n_genes": len(genes),
                        "match_type": mtype,
                        "matched_genes": matched,
                    })

        meta_blob = " ".join([
            r_id, r_title, res.get("description") or "",
            " ".join(res.get("tags") or []),
            " ".join(f.get("path", "") for f in res.get("files") or []),
        ]).lower()
        if ql in meta_blob:
            matched_files = [f["path"] for f in (res.get("files") or []) if ql in f["path"].lower()][:5]
            hits.append({
                "resource_id": r_id,
                "resource_title": r_title,
                "kind": r_kind,
                "set_name": "",
                "n_genes": (res.get("genesets") or {}).get("n_unique_genes", 0),
                "match_type": "resource_meta",
                "matched_genes": matched_files,
            })

    rank = {"gene_exact": 0, "set_name": 1, "gene_partial": 2, "resource_meta": 3}
    hits.sort(key=lambda h: (rank.get(h["match_type"], 9), h["resource_id"], h["set_name"]))
    return hits[:max(1, int(limit))]


def library_mtime(base=None) -> float:
    """Return newest modification timestamp across ``_library/`` metadata (fast version check)."""
    root = _safe_library_root(base, create=False)
    if root is None:
        return 0.0
    mtimes = [root.stat().st_mtime]
    for d in root.iterdir():
        if d.is_symlink() or not d.is_dir() or d.name.startswith((".", "_")):
            continue
        for fname in ("meta.yaml", "README.md", "genesets.json"):
            f = d / fname
            if f.exists() and not f.is_symlink():
                mtimes.append(f.stat().st_mtime)
    return max(mtimes, default=0.0)
