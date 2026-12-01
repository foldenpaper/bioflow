"""Rebuildable SQLite FTS5 memory index over BioFlow's Markdown/YAML/JSON files + stale lesson pruning.

Files on disk remain the single source of truth; the SQLite index can be deleted and rebuilt
at any time via `python -m bioflow memory index`.
"""
from __future__ import annotations

import contextlib
import datetime as _dt
import hashlib
import json
import os
import re
import sqlite3
import threading
import time
import uuid
from pathlib import Path

import yaml

from . import notebook as nb
from .project import ROOT, default_base, program_of, topic_id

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


def _query_terms(query: str) -> list[str]:
    terms: list[str] = []
    seen = set()
    for m in _ASCII_TOK.finditer(query or ""):
        w = m.group(0).lower().strip(".:/-")
        if w and w not in seen:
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


def _fts_query(query: str, join_op: str = "AND") -> str:
    terms = _query_terms(query)
    if not terms:
        return ""
    quoted = ['"' + t.replace('"', '""') + '"' for t in terms]
    return f" {join_op} ".join(quoted)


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


def _source_fingerprint(root: Path, base: Path) -> str:
    """Fast hash over source file paths, sizes and mtime_ns to detect index staleness."""
    paths: dict[str, Path] = {}

    def add(p: Path) -> None:
        if p.exists() and p.is_file():
            try:
                key = p.resolve().as_posix()
            except OSError:
                key = str(p)
            paths[key] = p

    add(root / "LESSONS.md")
    add(root / "learn" / "retired_lessons.md")
    add(root / "AGENTS.md")
    add(root / "style.json")
    if (root / "skills").exists():
        for sf in (root / "skills").glob("*.md"):
            add(sf)
    if (root / "methods").exists():
        for cf in (root / "methods").glob("*/card.yaml"):
            add(cf)

    if base.exists():
        for proj in nb.all_topics(base):
            prog = program_of(proj)
            add(nb.ledger_path(proj))
            for fname in ("plan.yaml", "progress.md", "todo.md", "decisions.yaml", "edits.jsonl"):
                add(proj / fname)
            for fname in ("decisions.yaml", "edits.jsonl"):
                add(prog / fname)
            add(proj / "literature" / "library.json")
            add(prog / "literature" / "library.json")
            add(proj / "results" / "run_params.jsonl")
            rdir = proj / "results" / "runs"
            if rdir.exists():
                for rf in rdir.glob("*/*"):
                    if rf.name in ("run.json", "steps.jsonl", "reflection.json"):
                        add(rf)
            adir = proj / "adhoc"
            if adir.exists():
                for mf in adir.glob("*/meta.yaml"):
                    add(mf)

    lib_dir = base / "_library"
    if lib_dir.exists():
        for lf in lib_dir.glob("*/*"):
            if lf.name in ("meta.yaml", "README.md", "genesets.json"):
                add(lf)

    h = hashlib.sha256()
    for k in sorted(paths):
        try:
            st = paths[k].stat()
            h.update(f"{k}|{st.st_size}|{st.st_mtime_ns}\n".encode("utf-8"))
        except OSError:
            continue
    return h.hexdigest()


def _needs_rebuild(db: Path, root: Path, base: Path) -> bool:
    if not db.exists():
        return True
    try:
        with contextlib.closing(sqlite3.connect(str(db))) as conn:
            meta = dict(conn.execute("SELECT key, value FROM meta").fetchall())
    except sqlite3.Error:
        return True
    if meta.get("root") != str(root.resolve()) or meta.get("base") != str(base.resolve()):
        return True
    return meta.get("fingerprint") != _source_fingerprint(root, base)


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
    return chunks


def _collect_project_data(base: Path) -> tuple[list[dict], list[dict]]:
    chunks: list[dict] = []
    card_hist: list[dict] = []
    hist_seen: set[tuple[str, str, str, str, str, str]] = set()
    seen_shared: set[Path] = set()
    if not base.exists():
        return chunks, card_hist

    def _rel_to_base(p: Path, fallback: str) -> str:
        try:
            return p.resolve().relative_to(base.resolve()).as_posix()
        except ValueError:
            return fallback

    def _once(p: Path) -> bool:
        rp = p.resolve()
        if rp in seen_shared:
            return False
        seen_shared.add(rp)
        return True

    for proj in nb.all_topics(base):
        tid = topic_id(proj)
        prog_root = program_of(proj)
        shared_tid = topic_id(prog_root) if prog_root != proj else tid
        prefix = _rel_to_base(proj, tid)
        meta_info = nb.summarize(proj)
        topic_title = meta_info.get("topic") or tid

        # datasets.yaml (may be shared by all sub-topics under prog_root)
        df_path = nb.ledger_path(proj)
        if df_path.exists() and _once(df_path):
            raw = df_path.read_text(encoding="utf-8")
            lines = raw.splitlines()
            ds_rel = _rel_to_base(df_path, f"{prefix}/datasets.yaml")
            cur = 0
            for d in nb.read_datasets(proj):
                did = str(d.get("id") or "")
                ln = _find_yaml_item_line(lines, "id", did, start=cur) if did else 1
                if did:
                    cur = ln
                chunks.append({
                    "kind": "dataset",
                    "title": f"{shared_tid} · {did}: {d.get('title', '')}",
                    "body": yaml.safe_dump(d, sort_keys=False, allow_unicode=True),
                    "source_file": ds_rel,
                    "source_line": ln,
                    "project": tid if df_path.parent.resolve() == proj.resolve() else shared_tid,
                    "entity_id": did,
                    "date": "",
                    "meta": {"modality": d.get("modality"), "status": d.get("status")},
                })

        # plan.yaml
        pf = proj / "plan.yaml"
        if pf.exists():
            raw = pf.read_text(encoding="utf-8")
            lines = raw.splitlines()
            try:
                plan = yaml.safe_load(raw) or {}
            except yaml.YAMLError:
                plan = {}
            rel = f"{prefix}/plan.yaml"
            if plan.get("hypothesis"):
                chunks.append({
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

        # progress.md + run_params.jsonl -> chunks & card_history
        prog_f = proj / "progress.md"
        params_by = {}
        rpf = proj / "results" / "run_params.jsonl"
        if rpf.exists():
            for line in rpf.read_text(encoding="utf-8").splitlines():
                try:
                    rec = json.loads(line)
                    params_by[(rec.get("dataset"), rec.get("card"))] = rec.get("params")
                except ValueError:
                    continue
        if prog_f.exists():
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

        # todo.md
        tf = proj / "todo.md"
        if tf.exists():
            rel = f"{prefix}/todo.md"
            for ln, line in enumerate(tf.read_text(encoding="utf-8").splitlines(), 1):
                if line.lstrip().startswith("- ["):
                    dm = re.search(r"@(\d{4}-\d{2}-\d{2})", line)
                    chunks.append({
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

        # decisions.yaml (topic + shared program decisions)
        for decf in (proj / "decisions.yaml", prog_root / "decisions.yaml"):
            if not decf.exists() or not _once(decf):
                continue
            raw = decf.read_text(encoding="utf-8")
            lines = raw.splitlines()
            dec_tid = tid if decf.parent.resolve() == proj.resolve() else shared_tid
            rel = _rel_to_base(decf, f"{prefix}/decisions.yaml")
            try:
                decs = yaml.safe_load(raw) or []
            except yaml.YAMLError:
                decs = []
            cur = 0
            for d in decs:
                if not isinstance(d, dict):
                    continue
                key = str(d.get("key") or "")
                ln = _find_yaml_item_line(lines, "key", key, start=cur) if key else 1
                if key:
                    cur = ln
                chunks.append({
                    "kind": "decision",
                    "title": f"{dec_tid} · {d.get('title', key)}",
                    "body": f"{key} [{d.get('level')}/{d.get('status')}] {d.get('title', '')} "
                            f"{d.get('detail', '')} chosen={d.get('chosen')}",
                    "source_file": rel,
                    "source_line": ln,
                    "project": dec_tid,
                    "entity_id": key,
                    "date": str(d.get("time") or "")[:10],
                    "meta": {"level": d.get("level"), "status": d.get("status"), "chosen": d.get("chosen")},
                })

        # edits.jsonl (topic + shared program edits)
        for ef in (proj / "edits.jsonl", prog_root / "edits.jsonl"):
            if not ef.exists() or not _once(ef):
                continue
            ed_tid = tid if ef.parent.resolve() == proj.resolve() else shared_tid
            rel = _rel_to_base(ef, f"{prefix}/edits.jsonl")
            for ln, line in enumerate(ef.read_text(encoding="utf-8").splitlines(), 1):
                if not line.strip():
                    continue
                try:
                    ed = json.loads(line)
                except ValueError:
                    continue
                chunks.append({
                    "kind": "edit",
                    "title": f"{ed_tid} · edit {ed.get('item', '')}",
                    "body": f"{ed.get('item', '')} {ed.get('action', '')} {ed.get('where', '')} "
                            f"{ed.get('before', '')} -> {ed.get('after', '')} {ed.get('note', '')}",
                    "source_file": rel,
                    "source_line": ln,
                    "project": ed_tid,
                    "entity_id": ed.get("where", ""),
                    "date": str(ed.get("at") or "")[:10],
                    "meta": {},
                })

        # literature/library.json (topic + shared program library)
        for lib_f in (proj / "literature" / "library.json", prog_root / "literature" / "library.json"):
            if not lib_f.exists() or not _once(lib_f):
                continue
            lib_tid = tid if lib_f.parent.parent.resolve() == proj.resolve() else shared_tid
            rel = _rel_to_base(lib_f, f"{prefix}/literature/library.json")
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
                    "kind": "literature",
                    "title": item.get("title") or key,
                    "body": f"{key} {item.get('title', '')} {item.get('abstract', '')} "
                            f"PMID:{item.get('pmid', '')} DOI:{item.get('doi', '')}",
                    "source_file": rel,
                    "source_line": ln,
                    "project": lib_tid,
                    "entity_id": key,
                    "date": str(item.get("year") or ""),
                    "meta": {"doi": item.get("doi"), "pmid": item.get("pmid")},
                })

        # runs, steps.jsonl card history, & reflections
        rdir = proj / "results" / "runs"
        if rdir.exists():
            for run_folder in sorted(p for p in rdir.iterdir() if p.is_dir()):
                rid = run_folder.name
                rj = run_folder / "run.json"
                if rj.exists():
                    try:
                        rdata = json.loads(rj.read_text(encoding="utf-8"))
                    except (OSError, ValueError):
                        rdata = {}
                    chunks.append({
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
                if stf.exists():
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
                if rf.exists():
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

        # adhoc steps (if any)
        adir = proj / "adhoc"
        if adir.exists():
            for mf in sorted(adir.glob("*/meta.yaml")):
                try:
                    m = yaml.safe_load(mf.read_text(encoding="utf-8")) or {}
                except yaml.YAMLError:
                    m = {}
                chunks.append({
                    "kind": "adhoc",
                    "title": f"{tid} · adhoc:{m.get('step', mf.parent.name)}",
                    "body": yaml.safe_dump(m, sort_keys=False, allow_unicode=True),
                    "source_file": f"{prefix}/adhoc/{mf.parent.name}/meta.yaml",
                    "source_line": 1,
                    "project": tid,
                    "entity_id": m.get("step") or mf.parent.name,
                    "date": str(m.get("created") or "")[:10],
                    "meta": {"slot": m.get("slot")},
                })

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
    return chunks


def _populate_conn(conn: sqlite3.Connection, all_chunks: list[dict], card_hist: list[dict],
                   built_at: str, root: Path, base: Path, fp: str) -> dict[str, int]:
    conn.execute("DROP TABLE IF EXISTS meta")
    conn.execute("DROP TABLE IF EXISTS chunks")
    conn.execute("DROP TABLE IF EXISTS chunks_fts")
    conn.execute("DROP TABLE IF EXISTS card_history")
    conn.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
    conn.execute(
        "CREATE TABLE chunks ("
        "id INTEGER PRIMARY KEY AUTOINCREMENT, "
        "kind TEXT, title TEXT, body TEXT, source_file TEXT, source_line INTEGER, "
        "project TEXT, entity_id TEXT, date TEXT, meta_json TEXT)"
    )
    conn.execute(
        "CREATE VIRTUAL TABLE chunks_fts USING fts5("
        "title_tok, body_tok, kind UNINDEXED, project UNINDEXED, entity_id UNINDEXED)"
    )
    conn.execute(
        "CREATE TABLE card_history ("
        "card_id TEXT, project TEXT, topic TEXT, dataset TEXT, step TEXT, "
        "status TEXT, updated TEXT, note TEXT, params_json TEXT, source_file TEXT, source_line INTEGER)"
    )
    counts: dict[str, int] = {}
    for ch in all_chunks:
        cur = conn.execute(
            "INSERT INTO chunks (kind, title, body, source_file, source_line, project, entity_id, date, meta_json) "
            "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
            (ch["kind"], ch["title"], ch["body"], ch["source_file"], int(ch["source_line"]),
             ch["project"], ch["entity_id"], ch["date"],
             json.dumps(ch.get("meta") or {}, ensure_ascii=False, default=str)),
        )
        rowid = cur.lastrowid
        conn.execute(
            "INSERT INTO chunks_fts (rowid, title_tok, body_tok, kind, project, entity_id) VALUES (?, ?, ?, ?, ?, ?)",
            (rowid, _fts_tokens(ch["title"]), _fts_tokens(ch["body"]),
             ch["kind"], ch["project"], ch["entity_id"]),
        )
        counts[ch["kind"]] = counts.get(ch["kind"], 0) + 1
    for r in card_hist:
        conn.execute(
            "INSERT INTO card_history (card_id, project, topic, dataset, step, status, updated, note, "
            "params_json, source_file, source_line) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
            (r["card_id"], r["project"], r["topic"], r["dataset"], r["step"], r["status"],
             r["updated"], r["note"], r["params_json"], r["source_file"], int(r["source_line"])),
        )
    conn.executemany(
        "INSERT INTO meta (key, value) VALUES (?, ?)",
        [
            ("built_at", built_at),
            ("root", str(root.resolve())),
            ("base", str(base.resolve())),
            ("fingerprint", fp),
            ("counts", json.dumps(counts, ensure_ascii=False)),
            ("n_chunks", str(len(all_chunks))),
            ("n_card_history", str(len(card_hist))),
        ],
    )
    return counts


def build_index(base=None, root: Path = ROOT, db_path=None) -> dict:
    """Build or rebuild the SQLite FTS5 index atomically from source files on disk."""
    root = Path(root)
    base = Path(base) if base is not None else default_base()
    db = Path(db_path) if db_path is not None else default_db_path()
    db.parent.mkdir(parents=True, exist_ok=True)

    with _BUILD_LOCK:
        tmp_db = db.with_name(f".{db.name}.{os.getpid()}.{threading.get_ident()}.{uuid.uuid4().hex[:8]}.tmp")
        repo_chunks = _collect_repo_chunks(root)
        proj_chunks, card_hist = _collect_project_data(base)
        lib_chunks = _collect_library_chunks(base)
        all_chunks = repo_chunks + proj_chunks + lib_chunks
        built_at = _now()
        fp = _source_fingerprint(root, base)

        try:
            with contextlib.closing(sqlite3.connect(str(tmp_db))) as conn:
                counts = _populate_conn(conn, all_chunks, card_hist, built_at, root, base, fp)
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
                    counts = _populate_conn(conn, all_chunks, card_hist, built_at, root, base, fp)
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


def search(query: str, *, kind: str | None = None, project: str | None = None, limit: int = 8,
           db_path=None, base=None, root: Path = ROOT, auto_build: bool = True,
           log_lesson_hits: bool = True, hits_path=None) -> list[dict]:
    """Full-text search across indexed BioFlow files with exact source_file:source_line pointers."""
    eff_root = Path(root)
    eff_base = Path(base) if base is not None else default_base()
    db = Path(db_path) if db_path is not None else default_db_path()
    limit = max(1, min(100, int(limit)))
    if not db.exists() or (auto_build and _needs_rebuild(db, eff_root, eff_base)):
        if not auto_build:
            return []
        build_index(base=eff_base, root=eff_root, db_path=db)

    q_str = (query or "").strip()
    if not q_str:
        return []

    terms = _query_terms(q_str)
    where = []
    extra_params: list = []
    if kind:
        where.append("c.kind = ?")
        extra_params.append(kind)
    if project:
        where.append("c.project = ?")
        extra_params.append(project)
    extra_sql = (" AND " + " AND ".join(where)) if where else ""

    rows = []
    with contextlib.closing(sqlite3.connect(str(db))) as conn:
        conn.row_factory = sqlite3.Row
        for op in ("AND", "OR"):
            fts_q = _fts_query(q_str, join_op=op)
            if not fts_q:
                break
            sql = (
                "SELECT c.*, bm25(chunks_fts, 4.0, 1.0) AS rank "
                "FROM chunks_fts f JOIN chunks c ON c.id = f.rowid "
                f"WHERE chunks_fts MATCH ?{extra_sql} "
                "ORDER BY rank ASC LIMIT ?"
            )
            try:
                rows = conn.execute(sql, [fts_q, *extra_params, int(limit)]).fetchall()
            except sqlite3.OperationalError:
                rows = []
            if rows:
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


def brief(query: str, limit: int = 5, **kw) -> str:
    """Compact progressive-disclosure text summary with source pointers."""
    hits = search(query, limit=limit, **kw)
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
