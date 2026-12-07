"""Rebuildable SQLite FTS5 memory index over BioFlow's Markdown/YAML/JSON files + stale lesson pruning.

Files on disk remain the single source of truth; the SQLite index can be deleted and rebuilt
at any time via `python -m bioflow learn index`.
"""
from __future__ import annotations

import contextlib
import datetime as _dt
import hashlib
import json
import os
import re
import sqlite3
import stat
import threading
import time
import uuid
from pathlib import Path

import yaml

from . import notebook as nb
from .project import ROOT, default_base, program_of, read_meta, topic_id

SCHEMA_VERSION = "2"

_ASCII_TOK = re.compile(r"[A-Za-z0-9_.:/-]+")
_CJK_RUN = re.compile(r"[\u4e00-\u9fff]+")
_LESSON_RE = re.compile(r"^- \[(\d{4}-\d{2}-\d{2})\s*·\s*([^\]]+)\]\s*(.+)$")
_DATE_RE = re.compile(r"^\d{4}-\d{2}-\d{2}$")
_VERIFIED_RE = re.compile(r"\s*Verified:\s*(\d{4}-\d{2}-\d{2})\.?\s*$")
_BUILD_LOCK = threading.Lock()


def default_db_path() -> Path:
    env = os.environ.get("BIOFLOW_MEMORY_DB")
    return Path(env) if env else (Path.home() / ".bioflow" / "memory.sqlite")


def default_hits_path() -> Path:
    env = os.environ.get("BIOFLOW_LESSON_HITS")
    return Path(env) if env else (Path.home() / ".bioflow" / "lesson_hits.jsonl")


def _now() -> str:
    return _dt.datetime.now().astimezone().isoformat(timespec="seconds")


def _fts_tokens(text: str) -> str:
    """Tokenize mixed English/identifiers and CJK text into space-separated FTS5 tokens."""
    if not text:
        return ""
    tokens: list[str] = []
    for m in _ASCII_TOK.finditer(text):
        w = m.group(0).lower().strip(".:/-")
        if not w:
            continue
        tokens.append(w)
        parts = [p for p in re.split(r"[_.:/-]+", w) if p and p != w]
        tokens.extend(parts)
    for m in _CJK_RUN.finditer(text):
        run = m.group(0)
        for ch in run:
            tokens.append(ch)
        for i in range(len(run) - 1):
            tokens.append(run[i:i + 2])
    return " ".join(tokens)


_FTS_BOOL_STOP = frozenset({"and", "or", "not"})
_SYNONYM_CLUSTERS: tuple[tuple[str, ...], ...] = (
    ("scrna", "scrna-seq", "single-cell", "单细胞"),
    ("snrna", "snrna-seq", "single-nucleus", "nuclei", "单核"),
    ("spatial", "visium", "xenium", "cosmx", "空间转录组", "空间组学"),
    ("hepatic", "liver", "hepatocyte", "kupffer", "肝脏"),
    ("renal", "kidney", "肾脏"),
    ("pulmonary", "lung", "肺"),
    ("cardiac", "heart", "myocardial", "心脏"),
    ("mt", "mitochondrial", "mitochondria", "线粒体"),
    ("deg", "deseq2", "pydeseq2", "differential", "差异表达"),
    ("ora", "hypergeometric", "overrepresentation", "富集"),
    ("gsea", "prerank", "hallmark", "msigdb"),
    ("ccc", "liana", "ligand", "receptor", "细胞通讯"),
    ("doublet", "doublets", "scrublet", "scdblfinder", "双细胞"),
    ("tpu", "v5e1", "torch_xla"),
    ("survival", "cox", "kaplan", "hazard", "生存分析"),
    ("ortholog", "orthologs", "homolog", "同源"),
)
_SYNONYM_MAP: dict[str, tuple[str, ...]] = {
    term: cluster for cluster in _SYNONYM_CLUSTERS for term in cluster
}


def _query_terms(query: str) -> list[str]:
    raw_ascii = [m.group(0).lower().strip(".:/-") for m in _ASCII_TOK.finditer(query or "")]
    drop_bool = sum(1 for w in raw_ascii if w and w not in _FTS_BOOL_STOP) >= 1
    terms: list[str] = []
    seen = set()
    for w in raw_ascii:
        if not w or (drop_bool and w in _FTS_BOOL_STOP):
            continue
        if w not in seen:
            seen.add(w)
            terms.append(w)
    for m in _CJK_RUN.finditer(query or ""):
        run = m.group(0)
        if len(run) == 1:
            if run not in seen:
                seen.add(run)
                terms.append(run)
        else:
            for i in range(len(run) - 1):
                bg = run[i:i + 2]
                if bg not in seen:
                    seen.add(bg)
                    terms.append(bg)
    return terms


def _term_fts_expr(term: str, *, expand: bool = True) -> str:
    def _q(tok: str) -> str:
        return '"' + tok.replace('"', '""') + '"'

    alts = [ _q(term) ]
    if expand:
        # Check direct cluster or CJK bigram membership
        cluster = _SYNONYM_MAP.get(term)
        if cluster:
            for syn in cluster:
                if syn == term:
                    continue
                if _CJK_RUN.fullmatch(syn) and len(syn) >= 2:
                    bg_expr = " AND ".join(_q(syn[i:i + 2]) for i in range(len(syn) - 1))
                    alts.append(f"({bg_expr})")
                else:
                    alts.append(_q(syn))
    if len(alts) == 1:
        return alts[0]
    return "(" + " OR ".join(dict.fromkeys(alts)) + ")"


def _fts_query(query: str, join_op: str = "AND", *, expand: bool = True) -> str:
    terms = _query_terms(query)
    if not terms:
        return ""
    exprs = [_term_fts_expr(t, expand=expand) for t in terms]
    return f" {join_op} ".join(exprs)


def _find_line(lines: list[str], needle: str, start: int = 0) -> int:
    for i in range(max(0, start), len(lines)):
        if needle in lines[i]:
            return i + 1
    for i in range(0, min(max(0, start), len(lines))):
        if needle in lines[i]:
            return i + 1
    return 1


def _find_yaml_item_line(lines: list[str], key_name: str, value: str, start: int = 0) -> int:
    if not value:
        return 1
    pat = re.compile(rf"^\s*(?:-\s+)?{re.escape(key_name)}\s*:\s*['\"]?{re.escape(value)}['\"]?(?:\s|$|#)")
    for i in range(max(0, start), len(lines)):
        if pat.match(lines[i]):
            return i + 1
    for i in range(0, min(max(0, start), len(lines))):
        if pat.match(lines[i]):
            return i + 1
    return _find_line(lines, value, start=start)


def _find_json_line(lines: list[str], needles: list[str], start: int = 0) -> int:
    clean = [str(n) for n in needles if n]
    for needle in clean:
        q = f'"{needle}"'
        for i in range(max(0, start), len(lines)):
            if q in lines[i]:
                return i + 1
    for needle in clean:
        for i in range(max(0, start), len(lines)):
            if needle in lines[i]:
                return i + 1
    return 1


def _stat_reg(p: Path) -> tuple[int, int] | None:
    """Single-syscall regular-file stat returning (size, mtime_ns), or None."""
    try:
        st = os.stat(p)
    except OSError:
        return None
    if not stat.S_ISREG(st.st_mode):
        return None
    return (int(st.st_size), int(st.st_mtime_ns))


def _scandir_subdirs(d: Path) -> list[Path]:
    """List immediate non-hidden subdirectories sorted by name without extra stat calls."""
    try:
        with os.scandir(d) as it:
            return sorted(
                (Path(e.path) for e in it if e.is_dir(follow_symlinks=False) and not e.name.startswith((".", "_"))),
                key=lambda p: p.name,
            )
    except OSError:
        return []


def _hash_manifest_entries(entries: list[tuple[str, int, int]]) -> str:
    h = hashlib.sha256()
    for rel, size, mtime_ns in sorted(entries):
        h.update(f"{rel}|{size}|{mtime_ns}\n".encode("utf-8"))
    return h.hexdigest()


def _rel_posix(p: Path, root_dir: Path, fallback: str) -> str:
    try:
        return p.relative_to(root_dir).as_posix()
    except ValueError:
        try:
            return p.resolve().relative_to(root_dir.resolve()).as_posix()
        except ValueError:
            return fallback


def _scope_manifests(root: Path, base: Path, *, only_scopes: set[str] | None = None) -> dict[str, str]:
    """Per-scope SHA-256 fingerprints over file (rel_path, size, mtime_ns) via single-syscall stat."""
    out: dict[str, str] = {}
    want = set(only_scopes) if only_scopes is not None else None

    if want is None or "__repo__" in want:
        entries: list[tuple[str, int, int]] = []
        for rel in ("LESSONS.md", "learn/retired_lessons.md", "AGENTS.md", "style.json"):
            st = _stat_reg(root / rel)
            if st is not None:
                entries.append((rel, *st))
        sdir = root / "skills"
        if sdir.is_dir():
            try:
                with os.scandir(sdir) as it:
                    for e in it:
                        if e.name.endswith(".md") and e.is_file(follow_symlinks=False):
                            st = _stat_reg(Path(e.path))
                            if st is not None:
                                entries.append((f"skills/{e.name}", *st))
            except OSError:
                pass
        mdir = root / "methods"
        if mdir.is_dir():
            for sub in _scandir_subdirs(mdir):
                st = _stat_reg(sub / "card.yaml")
                if st is not None:
                    entries.append((f"methods/{sub.name}/card.yaml", *st))
        out["__repo__"] = _hash_manifest_entries(entries)

    if want is None or "__library__" in want:
        entries = []
        lib_dir = base / "_library"
        if lib_dir.is_dir():
            for sub in _scandir_subdirs(lib_dir):
                for fname in ("meta.yaml", "README.md", "genesets.json"):
                    st = _stat_reg(sub / fname)
                    if st is not None:
                        entries.append((f"_library/{sub.name}/{fname}", *st))
        out["__library__"] = _hash_manifest_entries(entries)

    need_projects = want is None or any(s.startswith(("prog:", "proj:")) for s in want)
    if need_projects and base.is_dir():
        prog_entries: dict[str, list[tuple[str, int, int]]] = {}
        seen_progs: set[str] = set()
        for proj in nb.all_topics(base):
            prog_root = program_of(proj)
            prog_scope = f"prog:{prog_root.name}"
            if (want is None or prog_scope in want) and prog_scope not in seen_progs:
                seen_progs.add(prog_scope)
                pent: list[tuple[str, int, int]] = []
                for fname in ("datasets.yaml", "decisions.yaml", "edits.jsonl", "literature/library.json"):
                    st = _stat_reg(prog_root / fname)
                    if st is not None:
                        pent.append((f"{prog_root.name}/{fname}", *st))
                prog_entries[prog_scope] = pent

            prefix = _rel_posix(proj, base, topic_id(proj))
            proj_scope = f"proj:{prefix}"
            if want is not None and proj_scope not in want:
                continue
            tent: list[tuple[str, int, int]] = []
            local_files = ["project.json", "plan.yaml", "progress.md", "todo.md", "results/run_params.jsonl"]
            if proj != prog_root:
                local_files.extend(["datasets.yaml", "decisions.yaml", "edits.jsonl", "literature/library.json"])
            for fname in local_files:
                st = _stat_reg(proj / fname)
                if st is not None:
                    tent.append((f"{prefix}/{fname}", *st))
            rdir = proj / "results" / "runs"
            if rdir.is_dir():
                for rsub in _scandir_subdirs(rdir):
                    for fname in ("run.json", "steps.jsonl", "reflection.json"):
                        st = _stat_reg(rsub / fname)
                        if st is not None:
                            tent.append((f"{prefix}/results/runs/{rsub.name}/{fname}", *st))
            adir = proj / "adhoc"
            if adir.is_dir():
                for asub in _scandir_subdirs(adir):
                    st = _stat_reg(asub / "meta.yaml")
                    if st is not None:
                        tent.append((f"{prefix}/adhoc/{asub.name}/meta.yaml", *st))
            out[proj_scope] = _hash_manifest_entries(tent)

        for pscope, pent in prog_entries.items():
            out[pscope] = _hash_manifest_entries(pent)
    return out


def _source_fingerprint(root: Path, base: Path) -> str:
    """Fast hash over source file paths, sizes and mtime_ns to detect index staleness."""
    scopes = _scope_manifests(root, base)
    h = hashlib.sha256()
    for k, v in sorted(scopes.items()):
        h.update(f"{k}={v}\n".encode("utf-8"))
    return h.hexdigest()


def _needs_rebuild(db: Path, root: Path, base: Path, *, scopes: set[str] | None = None) -> bool:
    if not db.exists():
        return True
    try:
        with contextlib.closing(sqlite3.connect(str(db))) as conn:
            meta = dict(conn.execute("SELECT key, value FROM meta").fetchall())
            if meta.get("schema_version") != SCHEMA_VERSION:
                return True
            if meta.get("root") != str(root.resolve()) or meta.get("base") != str(base.resolve()):
                return True
            if scopes is None:
                return meta.get("fingerprint") != _source_fingerprint(root, base)
            stored = dict(conn.execute("SELECT scope, fp FROM scope_hashes").fetchall())
    except sqlite3.Error:
        return True
    cur = _scope_manifests(root, base, only_scopes=scopes)
    return any(stored.get(s) != fp for s, fp in cur.items())


def _split_markdown_sections(text: str, rel_path: str, kind: str, title_prefix: str = "",
                             entity_id: str = "") -> list[dict]:
    lines = text.splitlines()
    chunks = []
    cur_title = title_prefix or rel_path
    cur_line = 1
    buf: list[str] = []

    def flush():
        body = "\n".join(buf).strip()
        if body:
            chunks.append({
                "kind": kind,
                "title": cur_title,
                "body": body,
                "source_file": rel_path,
                "source_line": cur_line,
                "project": "",
                "entity_id": entity_id,
                "date": "",
                "meta": {},
            })

    for idx, line in enumerate(lines, 1):
        if line.startswith("## ") or (line.startswith("# ") and idx == 1):
            flush()
            heading = line.lstrip("# ").strip()
            cur_title = f"{title_prefix}: {heading}" if title_prefix else heading
            cur_line = idx
            buf = [line]
        else:
            buf.append(line)
    flush()
    return chunks


def parse_lessons(root: Path = ROOT) -> list[dict]:
    """Parse LESSONS.md bullets with exact 1-based line numbers and stable deterministic IDs."""
    f = Path(root) / "LESSONS.md"
    if not f.exists():
        return []
    out = []
    for lineno, raw in enumerate(f.read_text(encoding="utf-8").splitlines(), 1):
        m = _LESSON_RE.match(raw.strip())
        if not m:
            continue
        dt_s, origin, rest = m.group(1), m.group(2).strip(), m.group(3).strip()
        text, why, applies, source, verified = rest, "", "", "", ""
        vm = _VERIFIED_RE.search(rest)
        if vm:
            verified, rest = vm.group(1), rest[:vm.start()].rstrip()
        if " Source:" in rest:
            rest, source = rest.rsplit(" Source:", 1)
            source = source.strip().rstrip(".")
        if " Applies to:" in rest:
            head, applies = rest.rsplit(" Applies to:", 1)
            applies = applies.strip().rstrip(".")
        else:
            head = rest
        if " Why:" in head:
            text, why = head.split(" Why:", 1)
            why = why.strip().rstrip(".")
        else:
            text = head
        text = text.strip().rstrip(".")
        lid = "lesson_" + hashlib.sha1(raw.strip().encode("utf-8")).hexdigest()[:10]
        out.append({
            "id": lid,
            "line": lineno,
            "date": dt_s,
            "origin": origin,
            "text": text,
            "why": why,
            "applies_to": applies,
            "source": source,
            "verified": verified,
            "raw": raw,
        })
    return out


def _collect_repo_chunks(root: Path) -> list[dict]:
    chunks: list[dict] = []
    agents_f = root / "AGENTS.md"
    if agents_f.exists():
        chunks.extend(_split_markdown_sections(agents_f.read_text(encoding="utf-8"), "AGENTS.md",
                                               "rule", "AGENTS.md", "AGENTS"))
    for ls in parse_lessons(root):
        chunks.append({
            "kind": "lesson",
            "title": ls["text"][:120],
            "body": ls["raw"],
            "source_file": "LESSONS.md",
            "source_line": ls["line"],
            "project": "",
            "entity_id": ls["id"],
            "date": ls["date"],
            "meta": {"origin": ls["origin"], "applies_to": ls["applies_to"], "why": ls["why"],
                     "source": ls["source"], "verified": ls["verified"]},
        })
    retired_f = root / "learn" / "retired_lessons.md"
    if retired_f.exists():
        for lineno, raw in enumerate(retired_f.read_text(encoding="utf-8").splitlines(), 1):
            if raw.startswith("- ["):
                chunks.append({
                    "kind": "retired_lesson",
                    "title": raw[2:122],
                    "body": raw,
                    "source_file": "learn/retired_lessons.md",
                    "source_line": lineno,
                    "project": "",
                    "entity_id": "retired_" + hashlib.sha1(raw.encode("utf-8")).hexdigest()[:10],
                    "date": raw[3:13] if _DATE_RE.match(raw[3:13]) else "",
                    "meta": {},
                })
    sdir = root / "skills"
    if sdir.exists():
        for sf in sorted(sdir.glob("*.md")):
            rel = f"skills/{sf.name}"
            chunks.extend(_split_markdown_sections(sf.read_text(encoding="utf-8"), rel,
                                                   "skill", rel, sf.stem))
    mdir = root / "methods"
    if mdir.exists():
        for cf in sorted(mdir.glob("*/card.yaml")):
            cid = cf.parent.name
            raw_text = cf.read_text(encoding="utf-8")
            try:
                c = yaml.safe_load(raw_text) or {}
            except yaml.YAMLError:
                c = {}
            rel = f"methods/{cid}/card.yaml"
            body = "\n".join([
                f"id: {cid}",
                f"title: {c.get('title', '')}",
                f"slot: {c.get('slot', '')}",
                f"modalities: {', '.join(c.get('modalities') or [])}",
                f"status: {c.get('status', '')}",
                f"when_to_use: {c.get('when_to_use', '')}",
                f"when_not_to_use: {c.get('when_not_to_use', '')}",
                "pitfalls: " + "; ".join(str(x) for x in c.get("pitfalls") or []),
                raw_text,
            ])
            chunks.append({
                "kind": "card",
                "title": f"{cid}: {c.get('title', '')}",
                "body": body,
                "source_file": rel,
                "source_line": 1,
                "project": "",
                "entity_id": cid,
                "date": "",
                "meta": {"slot": c.get("slot"), "status": c.get("status"),
                         "modalities": c.get("modalities") or []},
            })
    style_f = root / "style.json"
    if style_f.exists():
        chunks.append({
            "kind": "style",
            "title": "style.json",
            "body": style_f.read_text(encoding="utf-8"),
            "source_file": "style.json",
            "source_line": 1,
            "project": "",
            "entity_id": "style",
            "date": "",
            "meta": {},
        })
    for ch in chunks:
        ch.setdefault("scope", "__repo__")
    return chunks


def _collect_program_shared(prog_root: Path, base: Path) -> list[dict]:
    """Collect chunks for shared program-level files (datasets, decisions, edits, literature)."""
    chunks: list[dict] = []
    scope = f"prog:{prog_root.name}"
    shared_tid = topic_id(prog_root)
    prefix = _rel_posix(prog_root, base, shared_tid)

    df_path = prog_root / "datasets.yaml"
    if df_path.is_file():
        raw = df_path.read_text(encoding="utf-8")
        lines = raw.splitlines()
        cur = 0
        for d in nb.read_datasets(prog_root):
            did = str(d.get("id") or "")
            ln = _find_yaml_item_line(lines, "id", did, start=cur) if did else 1
            if did:
                cur = ln
            chunks.append({
                "scope": scope,
                "kind": "dataset",
                "title": f"{shared_tid} · {did}: {d.get('title', '')}",
                "body": yaml.safe_dump(d, sort_keys=False, allow_unicode=True),
                "source_file": f"{prefix}/datasets.yaml",
                "source_line": ln,
                "project": shared_tid,
                "entity_id": did,
                "date": "",
                "meta": {"modality": d.get("modality"), "status": d.get("status")},
            })

    decf = prog_root / "decisions.yaml"
    if decf.is_file():
        raw = decf.read_text(encoding="utf-8")
        lines = raw.splitlines()
        try:
            decs = yaml.safe_load(raw) or []
        except yaml.YAMLError:
            decs = []
        cur = 0
        for d in (decs if isinstance(decs, list) else []):
            if not isinstance(d, dict):
                continue
            key = str(d.get("key") or "")
            ln = _find_yaml_item_line(lines, "key", key, start=cur) if key else 1
            if key:
                cur = ln
            chunks.append({
                "scope": scope,
                "kind": "decision",
                "title": f"{shared_tid} · {d.get('title', key)}",
                "body": f"{key} [{d.get('level')}/{d.get('status')}] {d.get('title', '')} "
                        f"{d.get('detail', '')} chosen={d.get('chosen')}",
                "source_file": f"{prefix}/decisions.yaml",
                "source_line": ln,
                "project": shared_tid,
                "entity_id": key,
                "date": str(d.get("time") or "")[:10],
                "meta": {"level": d.get("level"), "status": d.get("status"), "chosen": d.get("chosen")},
            })

    ef = prog_root / "edits.jsonl"
    if ef.is_file():
        for ln, line in enumerate(ef.read_text(encoding="utf-8").splitlines(), 1):
            if not line.strip():
                continue
            try:
                ed = json.loads(line)
            except ValueError:
                continue
            chunks.append({
                "scope": scope,
                "kind": "edit",
                "title": f"{shared_tid} · edit {ed.get('item', '')}",
                "body": f"{ed.get('item', '')} {ed.get('action', '')} {ed.get('where', '')} "
                        f"{ed.get('before', '')} -> {ed.get('after', '')} {ed.get('note', '')}",
                "source_file": f"{prefix}/edits.jsonl",
                "source_line": ln,
                "project": shared_tid,
                "entity_id": ed.get("where", ""),
                "date": str(ed.get("at") or "")[:10],
                "meta": {},
            })

    lib_f = prog_root / "literature" / "library.json"
    if lib_f.is_file():
        raw_lib = lib_f.read_text(encoding="utf-8")
        lib_lines = raw_lib.splitlines()
        try:
            lib = json.loads(raw_lib)
        except (OSError, ValueError):
            lib = {}
        entries = lib.values() if isinstance(lib, dict) else lib if isinstance(lib, list) else []
        lib_cur = 0
        for item in entries:
            if not isinstance(item, dict):
                continue
            key = str(item.get("key") or item.get("pmid") or item.get("doi") or "")
            ln = _find_json_line(lib_lines, [key, item.get("pmid", ""), item.get("doi", ""),
                                             item.get("title", "")[:60]], start=lib_cur)
            lib_cur = ln
            chunks.append({
                "scope": scope,
                "kind": "literature",
                "title": item.get("title") or key,
                "body": f"{key} {item.get('title', '')} {item.get('abstract', '')} "
                        f"PMID:{item.get('pmid', '')} DOI:{item.get('doi', '')}",
                "source_file": f"{prefix}/literature/library.json",
                "source_line": ln,
                "project": shared_tid,
                "entity_id": key,
                "date": str(item.get("year") or ""),
                "meta": {"doi": item.get("doi"), "pmid": item.get("pmid")},
            })
    return chunks


def _collect_topic_only(proj: Path, base: Path) -> tuple[list[dict], list[dict]]:
    """Collect chunks and card history for a single topic folder without calling nb.summarize."""
    chunks: list[dict] = []
    card_hist: list[dict] = []
    hist_seen: set[tuple[str, str, str, str, str, str]] = set()
    tid = topic_id(proj)
    prog_root = program_of(proj)
    prefix = _rel_posix(proj, base, tid)
    scope = f"proj:{prefix}"
    topic_title = read_meta(proj).get("topic") or tid

    if proj != prog_root:
        df_path = proj / "datasets.yaml"
        if df_path.is_file():
            raw = df_path.read_text(encoding="utf-8")
            lines = raw.splitlines()
            cur = 0
            for d in nb.read_datasets(proj):
                did = str(d.get("id") or "")
                ln = _find_yaml_item_line(lines, "id", did, start=cur) if did else 1
                if did:
                    cur = ln
                chunks.append({
                    "scope": scope,
                    "kind": "dataset",
                    "title": f"{tid} · {did}: {d.get('title', '')}",
                    "body": yaml.safe_dump(d, sort_keys=False, allow_unicode=True),
                    "source_file": f"{prefix}/datasets.yaml",
                    "source_line": ln,
                    "project": tid,
                    "entity_id": did,
                    "date": "",
                    "meta": {"modality": d.get("modality"), "status": d.get("status")},
                })

    pf = proj / "plan.yaml"
    if pf.is_file():
        raw = pf.read_text(encoding="utf-8")
        lines = raw.splitlines()
        try:
            plan = yaml.safe_load(raw) or {}
        except yaml.YAMLError:
            plan = {}
        rel = f"{prefix}/plan.yaml"
        if plan.get("hypothesis"):
            chunks.append({
                "scope": scope,
                "kind": "plan",
                "title": f"{tid} · hypothesis",
                "body": yaml.safe_dump({"topic": plan.get("topic"), "hypothesis": plan["hypothesis"]},
                                       sort_keys=False, allow_unicode=True),
                "source_file": rel,
                "source_line": _find_yaml_item_line(lines, "hypothesis", ""),
                "project": tid,
                "entity_id": "hypothesis",
                "date": "",
                "meta": {"status": plan.get("status")},
            })
        cur = 0
        for d in plan.get("datasets") or []:
            did = str(d.get("id") or "")
            ln = _find_yaml_item_line(lines, "id", did, start=cur) if did else 1
            if did:
                cur = ln
            chunks.append({
                "scope": scope,
                "kind": "plan",
                "title": f"{tid} · plan {did}",
                "body": yaml.safe_dump({k: d.get(k) for k in ("id", "modality", "contrast", "steps", "params") if k in d},
                                       sort_keys=False, allow_unicode=True),
                "source_file": rel,
                "source_line": ln,
                "project": tid,
                "entity_id": did,
                "date": "",
                "meta": {"status": plan.get("status")},
            })

    prog_f = proj / "progress.md"
    params_by = {}
    rpf = proj / "results" / "run_params.jsonl"
    if rpf.is_file():
        for line in rpf.read_text(encoding="utf-8").splitlines():
            try:
                rec = json.loads(line)
                params_by[(rec.get("dataset"), rec.get("card"))] = rec.get("params")
            except ValueError:
                continue
    if prog_f.is_file():
        raw = prog_f.read_text(encoding="utf-8")
        lines = raw.splitlines()
        rel = f"{prefix}/progress.md"
        prog = nb.read_progress(proj)
        for ds, rows in prog.get("datasets", {}).items():
            ds_ln = _find_line(lines, f"### {ds}")
            row_cur = max(0, ds_ln - 1)
            body_lines = []
            for r in rows:
                body_lines.append(f"{r['step']} {r['label']} [{r['status']}] {r['method']} {r['note']}")
                for m in [x.strip() for x in (r.get("method") or "").split(",") if x.strip()]:
                    ln = _find_line(lines, m, start=row_cur)
                    row_cur = ln
                    hkey = (m, tid, ds, r["step"], r["status"], r.get("updated") or "")
                    hist_seen.add(hkey)
                    card_hist.append({
                        "scope": scope,
                        "card_id": m,
                        "project": tid,
                        "topic": topic_title,
                        "dataset": ds,
                        "step": r["step"],
                        "status": r["status"],
                        "updated": r.get("updated") or "",
                        "note": r.get("note") or "",
                        "params_json": json.dumps(params_by.get((ds, m)) or {}, ensure_ascii=False, default=str),
                        "source_file": rel,
                        "source_line": ln,
                    })
            chunks.append({
                "scope": scope,
                "kind": "progress",
                "title": f"{tid} · progress {ds}",
                "body": "\n".join(body_lines),
                "source_file": rel,
                "source_line": ds_ln,
                "project": tid,
                "entity_id": ds,
                "date": "",
                "meta": {},
            })

    tf = proj / "todo.md"
    if tf.is_file():
        rel = f"{prefix}/todo.md"
        for ln, line in enumerate(tf.read_text(encoding="utf-8").splitlines(), 1):
            if line.lstrip().startswith("- ["):
                dm = re.search(r"@(\d{4}-\d{2}-\d{2})", line)
                chunks.append({
                    "scope": scope,
                    "kind": "todo",
                    "title": f"{tid} · todo",
                    "body": line.strip(),
                    "source_file": rel,
                    "source_line": ln,
                    "project": tid,
                    "entity_id": f"todo_{ln}",
                    "date": dm.group(1) if dm else "",
                    "meta": {},
                })

    if proj != prog_root:
        decf = proj / "decisions.yaml"
        if decf.is_file():
            raw = decf.read_text(encoding="utf-8")
            lines = raw.splitlines()
            try:
                decs = yaml.safe_load(raw) or []
            except yaml.YAMLError:
                decs = []
            cur = 0
            for d in (decs if isinstance(decs, list) else []):
                if not isinstance(d, dict):
                    continue
                key = str(d.get("key") or "")
                ln = _find_yaml_item_line(lines, "key", key, start=cur) if key else 1
                if key:
                    cur = ln
                chunks.append({
                    "scope": scope,
                    "kind": "decision",
                    "title": f"{tid} · {d.get('title', key)}",
                    "body": f"{key} [{d.get('level')}/{d.get('status')}] {d.get('title', '')} "
                            f"{d.get('detail', '')} chosen={d.get('chosen')}",
                    "source_file": f"{prefix}/decisions.yaml",
                    "source_line": ln,
                    "project": tid,
                    "entity_id": key,
                    "date": str(d.get("time") or "")[:10],
                    "meta": {"level": d.get("level"), "status": d.get("status"), "chosen": d.get("chosen")},
                })

        ef = proj / "edits.jsonl"
        if ef.is_file():
            for ln, line in enumerate(ef.read_text(encoding="utf-8").splitlines(), 1):
                if not line.strip():
                    continue
                try:
                    ed = json.loads(line)
                except ValueError:
                    continue
                chunks.append({
                    "scope": scope,
                    "kind": "edit",
                    "title": f"{tid} · edit {ed.get('item', '')}",
                    "body": f"{ed.get('item', '')} {ed.get('action', '')} {ed.get('where', '')} "
                            f"{ed.get('before', '')} -> {ed.get('after', '')} {ed.get('note', '')}",
                    "source_file": f"{prefix}/edits.jsonl",
                    "source_line": ln,
                    "project": tid,
                    "entity_id": ed.get("where", ""),
                    "date": str(ed.get("at") or "")[:10],
                    "meta": {},
                })

        lib_f = proj / "literature" / "library.json"
        if lib_f.is_file():
            raw_lib = lib_f.read_text(encoding="utf-8")
            lib_lines = raw_lib.splitlines()
            try:
                lib = json.loads(raw_lib)
            except (OSError, ValueError):
                lib = {}
            entries = lib.values() if isinstance(lib, dict) else lib if isinstance(lib, list) else []
            lib_cur = 0
            for item in entries:
                if not isinstance(item, dict):
                    continue
                key = str(item.get("key") or item.get("pmid") or item.get("doi") or "")
                ln = _find_json_line(lib_lines, [key, item.get("pmid", ""), item.get("doi", ""),
                                                 item.get("title", "")[:60]], start=lib_cur)
                lib_cur = ln
                chunks.append({
                    "scope": scope,
                    "kind": "literature",
                    "title": item.get("title") or key,
                    "body": f"{key} {item.get('title', '')} {item.get('abstract', '')} "
                            f"PMID:{item.get('pmid', '')} DOI:{item.get('doi', '')}",
                    "source_file": f"{prefix}/literature/library.json",
                    "source_line": ln,
                    "project": tid,
                    "entity_id": key,
                    "date": str(item.get("year") or ""),
                    "meta": {"doi": item.get("doi"), "pmid": item.get("pmid")},
                })

    rdir = proj / "results" / "runs"
    if rdir.is_dir():
        for run_folder in _scandir_subdirs(rdir):
            rid = run_folder.name
            rj = run_folder / "run.json"
            if rj.is_file():
                try:
                    rdata = json.loads(rj.read_text(encoding="utf-8"))
                except (OSError, ValueError):
                    rdata = {}
                chunks.append({
                    "scope": scope,
                    "kind": "run",
                    "title": f"{tid} · run {rid} ({rdata.get('status', '')})",
                    "body": f"run {rid} status={rdata.get('status')} seed={rdata.get('seed')} "
                            f"datasets={','.join(rdata.get('datasets') or [])}",
                    "source_file": f"{prefix}/results/runs/{rid}/run.json",
                    "source_line": 1,
                    "project": tid,
                    "entity_id": rid,
                    "date": str(rdata.get("started") or "")[:10],
                    "meta": {"status": rdata.get("status")},
                })
            stf = run_folder / "steps.jsonl"
            if stf.is_file():
                st_rel = f"{prefix}/results/runs/{rid}/steps.jsonl"
                for ln, line in enumerate(stf.read_text(encoding="utf-8").splitlines(), 1):
                    if not line.strip():
                        continue
                    try:
                        sr = json.loads(line)
                    except ValueError:
                        continue
                    cid = str(sr.get("card") or "")
                    ds_s = str(sr.get("dataset") or "")
                    step_s = str(sr.get("slot") or "")[:2] or str(sr.get("id") or "")
                    status_s = str(sr.get("status") or "")
                    upd_s = str(sr.get("ended") or sr.get("started") or "")[:10]
                    if not cid:
                        continue
                    hkey = (cid, tid, ds_s, step_s, status_s, upd_s)
                    if hkey in hist_seen:
                        continue
                    hist_seen.add(hkey)
                    card_hist.append({
                        "scope": scope,
                        "card_id": cid,
                        "project": tid,
                        "topic": topic_title,
                        "dataset": ds_s,
                        "step": step_s,
                        "status": status_s,
                        "updated": upd_s,
                        "note": str(sr.get("note") or ""),
                        "params_json": json.dumps(sr.get("params") or {}, ensure_ascii=False, default=str),
                        "source_file": st_rel,
                        "source_line": ln,
                    })
            rf = run_folder / "reflection.json"
            if rf.is_file():
                raw_rf = rf.read_text(encoding="utf-8")
                ref_lines = raw_rf.splitlines()
                try:
                    ref_data = json.loads(raw_rf)
                except (OSError, ValueError):
                    ref_data = {}
                ref_cur = max(0, _find_line(ref_lines, '"entries"') - 1)
                for entry in ref_data.get("entries") or []:
                    ln = _find_json_line(ref_lines, [entry.get("id", ""), entry.get("cause_key", "")],
                                         start=ref_cur)
                    ref_cur = ln
                    chunks.append({
                        "scope": scope,
                        "kind": "reflection",
                        "title": f"{tid} · {entry.get('cause_key', '')} ({entry.get('dataset', '')})",
                        "body": f"{entry.get('category', '')} {entry.get('cause_key', '')} "
                                f"{entry.get('issue', '')} {entry.get('cause', '')} {entry.get('action', '')} "
                                f"card={entry.get('card') or ''} outcome={entry.get('outcome', '')}",
                        "source_file": f"{prefix}/results/runs/{rid}/reflection.json",
                        "source_line": ln,
                        "project": tid,
                        "entity_id": entry.get("cause_key") or entry.get("id") or rid,
                        "date": str((entry.get("source") or {}).get("date") or ref_data.get("time") or "")[:10],
                        "meta": {"card": entry.get("card"), "dataset": entry.get("dataset"),
                                 "outcome": entry.get("outcome"), "helped": entry.get("helped")},
                    })

    adir = proj / "adhoc"
    if adir.is_dir():
        for asub in _scandir_subdirs(adir):
            mf = asub / "meta.yaml"
            if not mf.is_file():
                continue
            try:
                m = yaml.safe_load(mf.read_text(encoding="utf-8")) or {}
            except yaml.YAMLError:
                m = {}
            chunks.append({
                "scope": scope,
                "kind": "adhoc",
                "title": f"{tid} · adhoc:{m.get('step', asub.name)}",
                "body": yaml.safe_dump(m, sort_keys=False, allow_unicode=True),
                "source_file": f"{prefix}/adhoc/{asub.name}/meta.yaml",
                "source_line": 1,
                "project": tid,
                "entity_id": m.get("step") or asub.name,
                "date": str(m.get("created") or "")[:10],
                "meta": {"slot": m.get("slot")},
            })

    return chunks, card_hist


def _collect_project_data(base: Path) -> tuple[list[dict], list[dict]]:
    chunks: list[dict] = []
    card_hist: list[dict] = []
    seen_progs: set[Path] = set()
    if not base.exists():
        return chunks, card_hist
    for proj in nb.all_topics(base):
        prog_root = program_of(proj)
        rp = prog_root.resolve()
        if rp not in seen_progs:
            seen_progs.add(rp)
            chunks.extend(_collect_program_shared(prog_root, base))
        tc, th = _collect_topic_only(proj, base)
        chunks.extend(tc)
        card_hist.extend(th)
    return chunks, card_hist


def _collect_library_chunks(base: Path) -> list[dict]:
    from . import library

    chunks: list[dict] = []
    for res in library.list_resources(base=base):
        rid = res["id"]
        title = res.get("title") or rid
        updated = str(res.get("updated") or "")[:10]
        rdir = library.library_dir(base) / rid
        gs_meta = res.get("genesets") or {}
        set_names = [s.get("name", "") for s in (gs_meta.get("sets") or []) if s.get("name")]
        file_names = [f.get("path", "") for f in (res.get("files") or []) if f.get("path")]
        summary_body = "\n".join([
            f"id: {rid}",
            f"title: {title}",
            f"kind: {res.get('kind', '')}",
            f"organism: {res.get('organism', '')}",
            "tags: " + ", ".join(res.get("tags") or []),
            f"description: {res.get('description', '')}",
            "sets: " + ", ".join(set_names),
            "files: " + ", ".join(file_names),
        ])
        chunks.append({
            "kind": "library",
            "title": f"资料库 · {title}",
            "body": summary_body,
            "source_file": f"_library/{rid}/meta.yaml",
            "source_line": 1,
            "project": "",
            "entity_id": rid,
            "date": updated,
            "meta": {"kind": res.get("kind"), "organism": res.get("organism"), "tags": res.get("tags") or []},
        })

        jf = rdir / "genesets.json"
        if jf.exists() and not jf.is_symlink():
            try:
                raw_jf = jf.read_text(encoding="utf-8")
                jf_lines = raw_jf.splitlines()
                gs_obj = json.loads(raw_jf)
                sets_map = gs_obj.get("sets") if isinstance(gs_obj, dict) else {}
                if not isinstance(sets_map, dict):
                    sets_map = {}
            except (OSError, UnicodeDecodeError, ValueError):
                jf_lines = []
                sets_map = {}
            cur = 0
            for sname, genes in sets_map.items():
                ln = _find_json_line(jf_lines, [sname], start=cur)
                cur = ln
                g_list = [str(g) for g in (genes or [])]
                chunks.append({
                    "kind": "library",
                    "title": f"{title} · {sname}",
                    "body": f"{rid} {title} {sname} ({len(g_list)} genes)\n" + " ".join(g_list),
                    "source_file": f"_library/{rid}/genesets.json",
                    "source_line": ln,
                    "project": "",
                    "entity_id": f"{rid}/{sname}",
                    "date": updated,
                    "meta": {"resource_id": rid, "set_name": sname, "n_genes": len(g_list)},
                })

        rf = rdir / "README.md"
        if rf.exists() and not rf.is_symlink():
            try:
                readme_txt = rf.read_text(encoding="utf-8")
            except (OSError, UnicodeDecodeError):
                readme_txt = ""
            if readme_txt:
                chunks.extend(_split_markdown_sections(
                    readme_txt,
                    f"_library/{rid}/README.md",
                    "library",
                    title_prefix=f"资料库 · {title}",
                    entity_id=rid,
                ))
    for ch in chunks:
        ch.setdefault("scope", "__library__")
    return chunks


def _collect_scope(scope: str, root: Path, base: Path) -> tuple[list[dict], list[dict]]:
    if scope == "__repo__":
        return _collect_repo_chunks(root), []
    if scope == "__library__":
        return _collect_library_chunks(base), []
    if scope.startswith("prog:"):
        prog_root = base / scope.split(":", 1)[1]
        return (_collect_program_shared(prog_root, base) if prog_root.is_dir() else []), []
    if scope.startswith("proj:"):
        proj = base / Path(scope.split(":", 1)[1])
        return _collect_topic_only(proj, base) if proj.is_dir() else ([], [])
    return [], []


def _insert_rows(conn: sqlite3.Connection, all_chunks: list[dict], card_hist: list[dict]) -> None:
    for ch in all_chunks:
        cur = conn.execute(
            "INSERT INTO chunks (scope, kind, title, body, source_file, source_line, project, entity_id, date, meta_json) "
            "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
            (ch.get("scope", ""), ch["kind"], ch["title"], ch["body"], ch["source_file"], int(ch["source_line"]),
             ch["project"], ch["entity_id"], ch["date"],
             json.dumps(ch.get("meta") or {}, ensure_ascii=False, default=str)),
        )
        rowid = cur.lastrowid
        conn.execute(
            "INSERT INTO chunks_fts (rowid, title_tok, body_tok, kind, project, entity_id) VALUES (?, ?, ?, ?, ?, ?)",
            (rowid, _fts_tokens(ch["title"]), _fts_tokens(ch["body"]),
             ch["kind"], ch["project"], ch["entity_id"]),
        )
    for r in card_hist:
        conn.execute(
            "INSERT INTO card_history (scope, card_id, project, topic, dataset, step, status, updated, note, "
            "params_json, source_file, source_line) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
            (r.get("scope", ""), r["card_id"], r["project"], r["topic"], r["dataset"], r["step"], r["status"],
             r["updated"], r["note"], r["params_json"], r["source_file"], int(r["source_line"])),
        )


def _refresh_meta(conn: sqlite3.Connection, built_at: str, root: Path, base: Path) -> tuple[dict[str, int], int, int]:
    counts: dict[str, int] = {}
    for kind, cnt in conn.execute("SELECT kind, COUNT(*) FROM chunks GROUP BY kind").fetchall():
        counts[str(kind)] = int(cnt)
    n_chunks = int(sum(counts.values()))
    n_hist = int(conn.execute("SELECT COUNT(*) FROM card_history").fetchone()[0])
    scope_rows = conn.execute("SELECT scope, fp FROM scope_hashes ORDER BY scope").fetchall()
    h = hashlib.sha256()
    for sc, sfp in scope_rows:
        h.update(f"{sc}={sfp}\n".encode("utf-8"))
    fp = h.hexdigest()
    conn.executemany(
        "INSERT OR REPLACE INTO meta (key, value) VALUES (?, ?)",
        [
            ("schema_version", SCHEMA_VERSION),
            ("built_at", built_at),
            ("root", str(root.resolve())),
            ("base", str(base.resolve())),
            ("fingerprint", fp),
            ("counts", json.dumps(counts, ensure_ascii=False)),
            ("n_chunks", str(n_chunks)),
            ("n_card_history", str(n_hist)),
        ],
    )
    return counts, n_chunks, n_hist


def _populate_conn(conn: sqlite3.Connection, all_chunks: list[dict], card_hist: list[dict],
                   built_at: str, root: Path, base: Path, scope_fps: dict[str, str]) -> dict[str, int]:
    conn.execute("DROP TABLE IF EXISTS meta")
    conn.execute("DROP TABLE IF EXISTS chunks")
    conn.execute("DROP TABLE IF EXISTS chunks_fts")
    conn.execute("DROP TABLE IF EXISTS card_history")
    conn.execute("DROP TABLE IF EXISTS scope_hashes")
    conn.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
    conn.execute(
        "CREATE TABLE chunks ("
        "id INTEGER PRIMARY KEY AUTOINCREMENT, scope TEXT DEFAULT '', "
        "kind TEXT, title TEXT, body TEXT, source_file TEXT, source_line INTEGER, "
        "project TEXT, entity_id TEXT, date TEXT, meta_json TEXT)"
    )
    conn.execute("CREATE INDEX idx_chunks_scope ON chunks(scope)")
    conn.execute(
        "CREATE VIRTUAL TABLE chunks_fts USING fts5("
        "title_tok, body_tok, kind UNINDEXED, project UNINDEXED, entity_id UNINDEXED)"
    )
    conn.execute(
        "CREATE TABLE card_history ("
        "scope TEXT DEFAULT '', card_id TEXT, project TEXT, topic TEXT, dataset TEXT, step TEXT, "
        "status TEXT, updated TEXT, note TEXT, params_json TEXT, source_file TEXT, source_line INTEGER)"
    )
    conn.execute("CREATE INDEX idx_card_history_scope ON card_history(scope)")
    conn.execute("CREATE TABLE scope_hashes (scope TEXT PRIMARY KEY, fp TEXT)")
    _insert_rows(conn, all_chunks, card_hist)
    conn.executemany("INSERT INTO scope_hashes (scope, fp) VALUES (?, ?)", sorted(scope_fps.items()))
    counts, _, _ = _refresh_meta(conn, built_at, root, base)
    return counts


def _sync_scopes_in_place(db: Path, root: Path, base: Path, *, scopes: set[str] | None = None) -> dict | None:
    try:
        with contextlib.closing(sqlite3.connect(str(db), timeout=5.0)) as conn:
            meta = dict(conn.execute("SELECT key, value FROM meta").fetchall())
            if meta.get("schema_version") != SCHEMA_VERSION:
                return None
            if meta.get("root") != str(root.resolve()) or meta.get("base") != str(base.resolve()):
                return None
            stored = dict(conn.execute("SELECT scope, fp FROM scope_hashes").fetchall())
    except sqlite3.Error:
        return None

    cur = _scope_manifests(root, base, only_scopes=scopes)
    removed = (set(stored) - set(cur)) if scopes is None else set()
    dirty = [sc for sc, sfp in cur.items() if stored.get(sc) != sfp]
    if not removed and not dirty:
        return {
            "db_path": str(db),
            "built_at": meta.get("built_at", ""),
            "n_chunks": int(meta.get("n_chunks") or 0),
            "n_card_history": int(meta.get("n_card_history") or 0),
            "counts": json.loads(meta.get("counts") or "{}"),
            "incremental": True,
            "updated_scopes": [],
        }

    new_chunks: list[dict] = []
    new_hist: list[dict] = []
    for sc in dirty:
        ch, chist = _collect_scope(sc, root, base)
        new_chunks.extend(ch)
        new_hist.extend(chist)

    built_at = _now()
    to_delete = sorted(removed | set(dirty))
    with contextlib.closing(sqlite3.connect(str(db), timeout=5.0)) as conn:
        conn.execute("BEGIN IMMEDIATE")
        for sc in to_delete:
            conn.execute("DELETE FROM chunks_fts WHERE rowid IN (SELECT id FROM chunks WHERE scope = ?)", (sc,))
            conn.execute("DELETE FROM chunks WHERE scope = ?", (sc,))
            conn.execute("DELETE FROM card_history WHERE scope = ?", (sc,))
            conn.execute("DELETE FROM scope_hashes WHERE scope = ?", (sc,))
        _insert_rows(conn, new_chunks, new_hist)
        conn.executemany(
            "INSERT OR REPLACE INTO scope_hashes (scope, fp) VALUES (?, ?)",
            [(sc, cur[sc]) for sc in dirty],
        )
        counts, n_chunks, n_hist = _refresh_meta(conn, built_at, root, base)
        conn.commit()

    return {
        "db_path": str(db),
        "built_at": built_at,
        "n_chunks": n_chunks,
        "n_card_history": n_hist,
        "counts": counts,
        "incremental": True,
        "updated_scopes": sorted(to_delete),
    }


def build_index(base=None, root: Path = ROOT, db_path=None, *,
                force: bool = False, scopes: set[str] | None = None) -> dict:
    """Build or incrementally update the SQLite FTS5 index from source files on disk."""
    root = Path(root)
    base = Path(base) if base is not None else default_base()
    db = Path(db_path) if db_path is not None else default_db_path()
    db.parent.mkdir(parents=True, exist_ok=True)

    with _BUILD_LOCK:
        if db.exists() and not force:
            inc = _sync_scopes_in_place(db, root, base, scopes=scopes)
            if inc is not None:
                return inc

        tmp_db = db.with_name(f".{db.name}.{os.getpid()}.{threading.get_ident()}.{uuid.uuid4().hex[:8]}.tmp")
        scope_fps = _scope_manifests(root, base, only_scopes=scopes)
        all_chunks: list[dict] = []
        card_hist: list[dict] = []
        if scopes is None:
            all_chunks.extend(_collect_repo_chunks(root))
            proj_chunks, card_hist = _collect_project_data(base)
            all_chunks.extend(proj_chunks)
            all_chunks.extend(_collect_library_chunks(base))
        else:
            for sc in sorted(scope_fps):
                ch, chist = _collect_scope(sc, root, base)
                all_chunks.extend(ch)
                card_hist.extend(chist)
        built_at = _now()

        try:
            with contextlib.closing(sqlite3.connect(str(tmp_db))) as conn:
                counts = _populate_conn(conn, all_chunks, card_hist, built_at, root, base, scope_fps)
                conn.commit()
            last_err: PermissionError | None = None
            for _ in range(5):
                try:
                    os.replace(tmp_db, db)
                    last_err = None
                    break
                except PermissionError as exc:
                    last_err = exc
                    time.sleep(0.05)
            if last_err is not None:
                # Fallback if another process temporarily locked db on Windows
                with contextlib.closing(sqlite3.connect(str(db), timeout=5.0)) as conn:
                    conn.execute("BEGIN IMMEDIATE")
                    counts = _populate_conn(conn, all_chunks, card_hist, built_at, root, base, scope_fps)
                    conn.commit()
                tmp_db.unlink(missing_ok=True)
        except BaseException:
            tmp_db.unlink(missing_ok=True)
            raise

    return {
        "db_path": str(db),
        "built_at": built_at,
        "n_chunks": len(all_chunks),
        "n_card_history": len(card_hist),
        "counts": counts,
        "incremental": False,
        "updated_scopes": sorted(scope_fps),
    }


def status(db_path=None) -> dict:
    db = Path(db_path) if db_path is not None else default_db_path()
    if not db.exists():
        return {"exists": False, "db_path": str(db), "built_at": "", "n_chunks": 0, "counts": {}}
    with contextlib.closing(sqlite3.connect(str(db))) as conn:
        rows = dict(conn.execute("SELECT key, value FROM meta").fetchall())
    return {
        "exists": True,
        "db_path": str(db),
        "built_at": rows.get("built_at", ""),
        "n_chunks": int(rows.get("n_chunks") or 0),
        "n_card_history": int(rows.get("n_card_history") or 0),
        "counts": json.loads(rows.get("counts") or "{}"),
    }


def _make_snippet(body: str, terms: list[str], width: int = 180) -> str:
    flat = " ".join(body.split())
    if len(flat) <= width:
        return flat
    low = flat.lower()
    pos = -1
    for t in terms:
        i = low.find(t.lower())
        if i >= 0:
            pos = i
            break
    if pos < 0:
        return flat[:width - 1] + "…"
    start = max(0, pos - 40)
    end = min(len(flat), start + width)
    out = flat[start:end]
    if start > 0:
        out = "…" + out
    if end < len(flat):
        out = out + "…"
    return out


def _log_lesson_hits(hits: list[dict], query: str, hits_path: Path) -> None:
    lessons = [h for h in hits if h.get("kind") == "lesson" and h.get("entity_id")]
    if not lessons:
        return
    hits_path.parent.mkdir(parents=True, exist_ok=True)
    ts = _now()
    with hits_path.open("a", encoding="utf-8") as fh:
        for h in lessons:
            fh.write(json.dumps({
                "lesson_id": h["entity_id"],
                "time": ts,
                "query": query[:120],
                "project": h.get("project") or "",
                "source_file": h.get("source_file", ""),
            }, ensure_ascii=False) + "\n")


def _resolve_project_scopes(base: Path, project: str) -> tuple[set[str], list[str]] | None:
    """Resolve a project/topic name or path into matching scopes and SQL project ids."""
    from .project import _is_project_dir, resolve_topic
    raw = str(project).strip()
    if not raw or not base.is_dir():
        return None
    cand_paths: list[Path] = []
    p = Path(raw)
    if p.is_dir() and _is_project_dir(p):
        cand_paths.append(p)
    elif "/" in raw:
        try:
            rp = resolve_topic(base, raw)
            if _is_project_dir(rp):
                cand_paths.append(rp)
        except ValueError:
            pass
    elif _is_project_dir(base / raw):
        prog_dir = base / raw
        cand_paths.extend(nb.program_topics(prog_dir))
    if not cand_paths:
        for t in nb.all_topics(base):
            tid = topic_id(t)
            if raw in (tid, t.name, program_of(t).name):
                cand_paths.append(t)
    if not cand_paths:
        return None
    scopes = {"__repo__", "__library__"}
    proj_ids: list[str] = []
    for t in cand_paths:
        prog_root = program_of(t)
        scopes.add(f"prog:{prog_root.name}")
        scopes.add(f"proj:{_rel_posix(t, base, topic_id(t))}")
        proj_ids.extend([topic_id(t), prog_root.name])
    return scopes, sorted(set(proj_ids))


def _target_scopes_for(base: Path, project: str | None, repo_only: bool) -> tuple[set[str] | None, list[str]]:
    if repo_only:
        return {"__repo__"}, []
    if project:
        resolved = _resolve_project_scopes(base, project)
        if resolved is not None:
            return resolved
        return {"__repo__", "__library__"}, [str(project).strip()]
    return None, []


def search(query: str, *, kind: str | None = None, project: str | None = None, limit: int = 8,
           db_path=None, base=None, root: Path = ROOT, auto_build: bool = True,
           log_lesson_hits: bool = True, hits_path=None,
           repo_only: bool = False, include_global: bool = False) -> list[dict]:
    """Full-text search across indexed BioFlow files with exact source_file:source_line pointers."""
    eff_root = Path(root)
    eff_base = Path(base) if base is not None else default_base()
    db = Path(db_path) if db_path is not None else default_db_path()
    limit = max(1, min(100, int(limit)))
    target_scopes, proj_ids = _target_scopes_for(eff_base, project, repo_only)
    if not db.exists() or (auto_build and _needs_rebuild(db, eff_root, eff_base, scopes=target_scopes)):
        if not auto_build:
            return []
        build_index(base=eff_base, root=eff_root, db_path=db, scopes=target_scopes)

    q_str = (query or "").strip()
    if not q_str:
        return []

    terms = _query_terms(q_str)
    where = []
    extra_params: list = []
    if repo_only:
        where.append("c.scope = '__repo__'")
    if kind:
        where.append("c.kind = ?")
        extra_params.append(kind)
    if project and not repo_only:
        ids = proj_ids or [project]
        if include_global:
            ids = ["", *ids]
        marks = ", ".join("?" for _ in ids)
        where.append(f"c.project IN ({marks})")
        extra_params.extend(ids)
    extra_sql = (" AND " + " AND ".join(where)) if where else ""

    rows = []
    seen_ids: set[int] = set()
    with contextlib.closing(sqlite3.connect(str(db))) as conn:
        conn.row_factory = sqlite3.Row
        stages = [
            ("AND", False),  # 1. Exact all-term match
            ("AND", True),   # 2. Synonym-expanded all-concept match
            ("OR", True),    # 3. BM25 partial/synonym fallback when strict stages find nothing
        ]
        for op, exp in stages:
            if op == "OR" and rows:
                break
            fts_q = _fts_query(q_str, join_op=op, expand=exp)
            if not fts_q:
                break
            sql = (
                "SELECT c.*, bm25(chunks_fts, 4.0, 1.0) AS rank "
                "FROM chunks_fts f JOIN chunks c ON c.id = f.rowid "
                f"WHERE chunks_fts MATCH ?{extra_sql} "
                "ORDER BY rank ASC LIMIT ?"
            )
            try:
                cand = conn.execute(sql, [fts_q, *extra_params, int(limit)]).fetchall()
            except sqlite3.OperationalError:
                cand = []
            for r in cand:
                cid = int(r["id"])
                if cid not in seen_ids:
                    seen_ids.add(cid)
                    rows.append(r)
                    if len(rows) >= int(limit):
                        break
            if len(rows) >= int(limit):
                break

        if not rows:
            like = f"%{q_str}%"
            sql = (
                "SELECT c.*, 0.0 AS rank FROM chunks c "
                f"WHERE (c.title LIKE ? OR c.body LIKE ?){extra_sql} "
                "LIMIT ?"
            )
            rows = conn.execute(sql, [like, like, *extra_params, int(limit)]).fetchall()

    results = []
    for r in rows:
        try:
            meta = json.loads(r["meta_json"] or "{}")
        except ValueError:
            meta = {}
        results.append({
            "kind": r["kind"],
            "title": r["title"],
            "snippet": _make_snippet(r["body"], terms or [q_str]),
            "source_file": r["source_file"],
            "source_line": int(r["source_line"]),
            "project": r["project"],
            "entity_id": r["entity_id"],
            "date": r["date"],
            "score": round(-float(r["rank"]), 4),
            "meta": meta,
        })

    if log_lesson_hits and results:
        hp = Path(hits_path) if hits_path is not None else default_hits_path()
        _log_lesson_hits(results, q_str, hp)
    return results


def brief(query: str, limit: int = 5, *, project: str | None = None,
          repo_only: bool = False, **kw) -> str:
    """Compact progressive-disclosure text summary with source pointers."""
    hits = search(
        query,
        limit=limit,
        project=project,
        repo_only=repo_only,
        include_global=bool(project),
        **kw,
    )
    if not hits:
        return "no matching memory entries"
    lines = []
    for h in hits:
        loc = f"{h['source_file']}:{h['source_line']}"
        lines.append(f"- [{h['kind']}] {h['title']} ({loc}): {h['snippet']}")
    return "\n".join(lines)


def card_profile(card_id: str, *, db_path=None, base=None, root: Path = ROOT, auto_build: bool = True) -> dict:
    """Aggregate card metadata, benchmark summary, cross-project usage/failures and reflections."""
    from . import methods as M

    eff_root = Path(root)
    eff_base = Path(base) if base is not None else default_base()
    db = Path(db_path) if db_path is not None else default_db_path()
    if (not db.exists() and auto_build) or (auto_build and _needs_rebuild(db, eff_root, eff_base)):
        build_index(base=eff_base, root=eff_root, db_path=db)

    try:
        card = M.get(card_id)
        from . import bench
        b_sum = bench.summary(card)
        code_f = card["_dir"] / ("run.R" if card.get("language") == "r" else "run.py")
        defaults = nb._read_defaults(code_f.read_text(encoding="utf-8"))[0] if code_f.exists() else {}
        meta = {
            "id": card_id,
            "title": card.get("title"),
            "slot": card.get("slot"),
            "status": card.get("status"),
            "default": bool(card.get("default")),
            "bench": b_sum,
            "source_file": f"methods/{card_id}/card.yaml",
        }
    except KeyError:
        meta = {"id": card_id, "title": card_id, "slot": "", "status": "unknown", "default": False,
                "bench": {}, "source_file": ""}
        defaults = {}

    history = []
    reflections = []
    decisions_hits = []
    if db.exists():
        with contextlib.closing(sqlite3.connect(str(db))) as conn:
            conn.row_factory = sqlite3.Row
            hrows = conn.execute(
                "SELECT * FROM card_history WHERE card_id = ? ORDER BY updated DESC", (card_id,)
            ).fetchall()
            for r in hrows:
                try:
                    params = json.loads(r["params_json"] or "{}")
                except ValueError:
                    params = {}
                changed = {k: v for k, v in params.items() if k in defaults and defaults[k] != v}
                history.append({
                    "project": r["project"],
                    "topic": r["topic"],
                    "dataset": r["dataset"],
                    "step": r["step"],
                    "status": r["status"],
                    "updated": r["updated"],
                    "note": r["note"],
                    "params": params,
                    "changed_params": changed,
                    "source_file": r["source_file"],
                    "source_line": int(r["source_line"]),
                })
        reflections = search(card_id, kind="reflection", limit=10, db_path=db, base=base, root=root,
                             auto_build=False, log_lesson_hits=False)
        decisions_hits = search(card_id, kind="decision", limit=10, db_path=db, base=base, root=root,
                                auto_build=False, log_lesson_hits=False)

    lessons = search(card_id, kind="lesson", limit=10, db_path=db, base=base, root=root,
                     auto_build=False, log_lesson_hits=False) if db.exists() else []
    return {
        "card": meta,
        "n_uses": len(history),
        "n_projects": len({h["project"] for h in history}),
        "n_failures": sum(1 for h in history if h["status"] == "failed"),
        "history": history,
        "reflections": reflections,
        "decisions": decisions_hits,
        "lessons": lessons,
    }


def cite_lesson(lesson_id: str, project: str = "", note: str = "", hits_path=None) -> dict:
    """Manually record a lesson citation so usage tracking stays current."""
    hp = Path(hits_path) if hits_path is not None else default_hits_path()
    hp.parent.mkdir(parents=True, exist_ok=True)
    rec = {"lesson_id": lesson_id, "time": _now(), "query": "manual_cite", "project": project, "note": note}
    with hp.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(rec, ensure_ascii=False) + "\n")
    return rec


def _read_hits(hits_path: Path) -> dict[str, list[str]]:
    by_id: dict[str, list[str]] = {}
    if not hits_path.exists():
        return by_id
    for line in hits_path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        try:
            r = json.loads(line)
        except ValueError:
            continue
        lid = r.get("lesson_id")
        dt = str(r.get("time") or "")[:10]
        if lid and dt:
            by_id.setdefault(lid, []).append(dt)
    return by_id


def lesson_usage(base=None, root: Path = ROOT, hits_path=None, stale_days: int = 90,
                 today: str | None = None) -> list[dict]:
    """Compute age, dynamic search hits, static project references, and staleness for each LESSONS.md bullet."""
    root = Path(root)
    base = Path(base) if base is not None else default_base()
    hp = Path(hits_path) if hits_path is not None else default_hits_path()
    today_dt = _dt.date.fromisoformat(today) if today else _dt.date.today()

    lessons = parse_lessons(root)
    from . import i18n
    hits_by_id = _read_hits(hp)
    mdir = root / "methods"
    card_ids = {f.parent.name for f in mdir.glob("*/card.yaml")} if mdir.exists() else set()

    # Collect project text & recorded dates (fallback to file mtime only when no date is recorded)
    proj_texts: list[tuple[str, str, str]] = []  # (project_id, date_str, text)
    if base.exists():
        for proj in nb.all_topics(base):
            tid = topic_id(proj)
            decf = proj / "decisions.yaml"
            if decf.exists():
                mtime_dt = _dt.date.fromtimestamp(decf.stat().st_mtime).isoformat()
                try:
                    decs = yaml.safe_load(decf.read_text(encoding="utf-8")) or []
                except yaml.YAMLError:
                    decs = []
                for dec in (decs if isinstance(decs, list) else []):
                    if not isinstance(dec, dict):
                        continue
                    dt_s = str(dec.get("time") or "")[:10]
                    if not _DATE_RE.match(dt_s):
                        dt_s = mtime_dt
                    proj_texts.append((tid, dt_s, yaml.safe_dump(dec, sort_keys=False, allow_unicode=True)))

            progf = proj / "progress.md"
            if progf.exists():
                mtime_dt = _dt.date.fromtimestamp(progf.stat().st_mtime).isoformat()
                for ds_id, rows in nb.read_progress(proj).get("datasets", {}).items():
                    for r in rows:
                        dt_s = str(r.get("updated") or "")[:10]
                        if not _DATE_RE.match(dt_s):
                            dt_s = mtime_dt
                        txt = f"{ds_id} {r.get('step', '')} {r.get('method', '')} {r.get('note', '')}"
                        proj_texts.append((tid, dt_s, txt))

            pf = proj / "plan.yaml"
            if pf.exists():
                raw_p = pf.read_text(encoding="utf-8")
                mtime_dt = _dt.date.fromtimestamp(pf.stat().st_mtime).isoformat()
                try:
                    pdata = yaml.safe_load(raw_p) or {}
                except yaml.YAMLError:
                    pdata = {}
                p_dt = str(pdata.get("approved_at") or pdata.get("date") or "")[:10]
                proj_texts.append((tid, p_dt if _DATE_RE.match(p_dt) else mtime_dt, raw_p))

            rdir = proj / "results" / "runs"
            if rdir.exists():
                for rf in rdir.glob("*/reflection.json"):
                    mtime_dt = _dt.date.fromtimestamp(rf.stat().st_mtime).isoformat()
                    try:
                        rdata = json.loads(rf.read_text(encoding="utf-8"))
                    except (OSError, ValueError):
                        continue
                    top_dt = str(rdata.get("time") or "")[:10]
                    for entry in rdata.get("entries") or []:
                        e_dt = str((entry.get("source") or {}).get("date") or top_dt)[:10]
                        if not _DATE_RE.match(e_dt):
                            e_dt = mtime_dt
                        proj_texts.append((tid, e_dt, json.dumps(entry, ensure_ascii=False)))

    out = []
    for ls in lessons:
        lid = ls["id"]
        created_dt = _dt.date.fromisoformat(ls["date"])
        age_days = max(0, (today_dt - created_dt).days)
        hit_dates = [d for d in hits_by_id.get(lid, []) if d >= ls["date"]]

        mentioned_cards = {cid for cid in card_ids if cid in ls["applies_to"] or cid in ls["text"]}
        static_dates: list[str] = []
        for _, dt_s, txt in proj_texts:
            if lid in txt or (mentioned_cards and any(c in txt for c in mentioned_cards)):
                if dt_s >= ls["date"]:
                    static_dates.append(dt_s)

        all_dates = [ls["date"], *hit_dates, *static_dates]
        last_used = max(all_dates)
        unused_days = max(0, (today_dt - _dt.date.fromisoformat(last_used)).days)
        out.append({
            **ls,
            "text_zh": i18n.lesson_text_zh(ls["raw"], root=root),
            "age_days": age_days,
            "hits": len(hit_dates),
            "static_refs": len(static_dates),
            "last_used": last_used,
            "unused_days": unused_days,
            "stale": unused_days >= stale_days,
        })
    return out


def propose_prune_lessons(base=None, stale_days: int = 90, root: Path = ROOT, hits_path=None,
                          today: str | None = None) -> list[dict]:
    """Queue stale LESSONS.md entries as `action: prune` proposals in learn/inbox/lessons.yaml."""
    from . import learn

    root = Path(root)
    today_s = today or _dt.date.today().isoformat()
    usage = lesson_usage(base=base, root=root, hits_path=hits_path, stale_days=stale_days, today=today_s)
    items = learn._read_lessons(root)
    existing_ids = {str(x.get("id") or "") for x in items}
    log_f = learn.paths(root)["log"]
    if log_f.exists():
        for line in log_f.read_text(encoding="utf-8").splitlines():
            try:
                rec = json.loads(line)
            except ValueError:
                continue
            if rec.get("kind") == "lesson" and rec.get("action") in ("reject", "accept"):
                existing_ids.add(str(rec.get("id") or ""))

    proposed = []
    for u in usage:
        if not u["stale"]:
            continue
        pid = f"prune_{u['id']}"
        if pid in existing_ids:
            continue
        item = {
            "id": pid,
            "action": "prune",
            "lesson_id": u["id"],
            "lesson_line": u["raw"],
            "text": u["text"],
            "why": f"Unused for {u['unused_days']} days (>= {stale_days}d threshold; {u['hits']} hits, {u['static_refs']} refs)",
            "applies_to": u["applies_to"] or "LESSONS.md",
            "source": f"LESSONS.md:{u['line']}",
            "found_by": "bioflow.memory",
            "state": "pending",
            "proposed": today_s,
            "proposed_by": "bioflow.memory",
        }
        items.append(item)
        proposed.append(item)
        existing_ids.add(pid)
    if proposed:
        learn._write_lessons(root, items)
    return proposed
