"""Archive superseded figures, tables, and plot_data out of the main results view.

Layout inside a project or sub-topic:
    <project>/results/_archive/<bundle_id>/
        manifest.json              machine-readable archive index (original & archived paths)
        README.md                  human-readable summary
        results/figures/...        archived figure files + review/<stem>/ + optional plot_data/
        results/tables/...         archived table files

Design invariants:
- Never deletes data; every archive action is lossless and reversible via ``restore()``.
- Moves files strictly out of ``results/figures/`` and ``results/tables/`` into ``results/_archive/``
  so neither the figure gallery, table studio (which recursively scans ``results/tables/``),
  nor ``bioflow status`` shows archived items in the active main line.
- Never touches ``results/runs/`` so run provenance logs remain intact.
- Refuses symlinks and any path outside ``results/figures/`` or ``results/tables/``.
"""
from __future__ import annotations

import glob as _glob
import json
import os
import re
import shutil
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable

from . import figure_review as _fr

DIR = "_archive"
MANIFEST = "manifest.json"
README = "README.md"
_BUNDLE_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,79}$")
_ITEM_RE = re.compile(r"^a\d{3,}$")
FIGURE_EXTS = (".png", ".pdf", ".svg", ".eps", ".tif", ".tiff", ".jpg", ".jpeg")
FIGURE_SIDECARS = (".check.json", ".caption.md")
TABLE_EXTS = (".csv", ".tsv", ".json", ".gmt", ".xlsx", ".xls", ".txt")


def _now() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def _today_bundle() -> str:
    return f"archived_{datetime.now(timezone.utc).strftime('%Y%m%d')}"


def validate_bundle_id(bundle: str) -> str:
    s = str(bundle or "").strip()
    if not s or "/" in s or "\\" in s or ".." in s or not _BUNDLE_RE.fullmatch(s):
        raise ValueError(f"invalid archive bundle id: {bundle!r}")
    return s


def validate_item_id(item_id: str) -> str:
    s = str(item_id or "").strip()
    if not _ITEM_RE.fullmatch(s):
        raise ValueError(f"invalid archive item id: {item_id!r}")
    return s


def _safe_child_dir(root: Path, *parts: str, create: bool = False) -> Path:
    """Resolve ``root / parts`` refusing any symlink along the chain."""
    cur = Path(root).resolve()
    if Path(root).is_symlink():
        raise ValueError("refusing symlink project root")
    for part in parts:
        if not part or part in (".", "..") or "/" in part or "\\" in part:
            raise ValueError(f"invalid path component: {part!r}")
        nxt = cur / part
        if nxt.is_symlink():
            raise ValueError(f"refusing symlink path: {nxt}")
        if nxt.exists():
            if not nxt.is_dir():
                raise ValueError(f"expected directory: {nxt}")
            if nxt.resolve() != nxt:
                raise ValueError(f"path escapes root: {nxt}")
        elif create:
            nxt.mkdir(parents=True, exist_ok=True)
        cur = nxt
    return cur


def archive_root(project, *, create: bool = False) -> Path:
    return _safe_child_dir(Path(project), "results", DIR, create=create)


def _bundle_dir(project, bundle: str, *, create: bool = False) -> Path:
    bid = validate_bundle_id(bundle)
    return _safe_child_dir(Path(project), "results", DIR, bid, create=create)


def _safe_rel_in_results(project: Path, rel: str, *, allowed_prefixes: tuple[str, ...]) -> tuple[Path, str]:
    """Validate and resolve a live path under ``results/figures/`` or ``results/tables/``."""
    proj = Path(project).resolve()
    if Path(project).is_symlink():
        raise ValueError("refusing symlink project root")
    norm = str(rel or "").strip().replace("\\", "/").lstrip("/")
    if not norm or ".." in Path(norm).parts:
        raise ValueError(f"invalid relative path: {rel!r}")
    if not any(norm == p.rstrip("/") or norm.startswith(p) for p in allowed_prefixes):
        raise ValueError(f"path must be inside {', '.join(allowed_prefixes)}: {rel!r}")
    if norm.startswith(f"results/{DIR}/") or norm == f"results/{DIR}":
        raise ValueError("cannot archive files inside results/_archive/")
    cur = proj
    for part in Path(norm).parts:
        if part in ("", ".", ".."):
            raise ValueError(f"invalid path component in {rel!r}")
        nxt = cur / part
        if nxt.is_symlink():
            raise ValueError(f"refusing symlink path: {norm}")
        cur = nxt
    if cur.exists() and cur.resolve() != cur:
        raise ValueError(f"path escapes project root: {norm}")
    return cur, norm


def _size_bytes(path: Path) -> int:
    if not path.exists():
        return 0
    if path.is_file():
        return path.stat().st_size
    total = 0
    for root, _, files in os.walk(path):
        for fn in files:
            fp = Path(root) / fn
            if not fp.is_symlink() and fp.is_file():
                total += fp.stat().st_size
    return total


def _atomic_write_json(path: Path, data: dict) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    tmp.replace(path)


def _write_readme(bdir: Path, manifest: dict) -> None:
    items = manifest.get("items") or []
    lines = [
        f"# Archive: {manifest.get('id', bdir.name)}",
        "",
        f"- Created: {manifest.get('created', '')}",
        f"- Updated: {manifest.get('updated', '')}",
        f"- By: {manifest.get('by', '')}",
    ]
    if manifest.get("title"):
        lines.append(f"- Title: {manifest['title']}")
    if manifest.get("note"):
        lines.append(f"- Note: {manifest['note']}")
    lines.extend([
        "",
        "## Items",
        "",
        "| ID | Kind | Name | Files | Archived At | Note |",
        "| --- | --- | --- | ---: | --- | --- |",
    ])
    for it in items:
        entries = it.get("entries") or []
        note = str(it.get("note") or "").replace("|", "\\|")
        lines.append(
            f"| {it.get('id', '')} | {it.get('kind', '')} | `{it.get('name', '')}` "
            f"| {len(entries)} | {str(it.get('archived_at', ''))[:19]} | {note} |"
        )
    lines.extend([
        "",
        "Restore with:",
        f"```bash",
        f"python -m bioflow fig archive restore <project> {manifest.get('id', bdir.name)}",
        "```",
        "",
    ])
    (bdir / README).write_text("\n".join(lines), encoding="utf-8")


def _load_manifest(bdir: Path) -> dict | None:
    mf = bdir / MANIFEST
    if mf.is_symlink() or not mf.is_file():
        return None
    try:
        data = json.loads(mf.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else None
    except (OSError, ValueError):
        return None


def _next_item_id(manifest: dict) -> str:
    nums = []
    for it in manifest.get("items") or []:
        m = re.fullmatch(r"a(\d+)", str(it.get("id", "")))
        if m:
            nums.append(int(m.group(1)))
    return f"a{(max(nums) if nums else 0) + 1:03d}"


def _open_or_init_manifest(
    project,
    bundle: str | None,
    *,
    title: str = "",
    note: str = "",
    by: str = "agent",
) -> tuple[Path, dict]:
    bid = validate_bundle_id(bundle or _today_bundle())
    bdir = _bundle_dir(project, bid, create=True)
    man = _load_manifest(bdir)
    now = _now()
    if man is None:
        man = {
            "id": bid,
            "title": str(title or "").strip(),
            "note": str(note or "").strip(),
            "created": now,
            "updated": now,
            "by": str(by or "agent").strip() or "agent",
            "items": [],
        }
    else:
        if title and not man.get("title"):
            man["title"] = str(title).strip()
        if note and not man.get("note"):
            man["note"] = str(note).strip()
        man["updated"] = now
    return bdir, man


def _move_entries_to_bundle(project: Path, bdir: Path, src_rels: list[str]) -> list[dict]:
    """Validate and move a list of project-relative paths into ``bdir`` atomically (pre-checked)."""
    proj = project.resolve()
    planned: list[tuple[Path, Path, str, bool, int]] = []
    seen: set[str] = set()
    for rel in src_rels:
        if rel in seen:
            continue
        seen.add(rel)
        src, norm = _safe_rel_in_results(
            proj, rel, allowed_prefixes=("results/figures/", "results/tables/")
        )
        if not src.exists():
            raise FileNotFoundError(f"path not found: {norm}")
        dst = bdir / Path(norm)
        if dst.is_symlink() or dst.exists():
            raise FileExistsError(f"archive destination already exists: {bdir.name}/{norm}")
        planned.append((src, dst, norm, src.is_dir(), _size_bytes(src)))

    entries: list[dict] = []
    for src, dst, norm, is_dir, sz in planned:
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(src), str(dst))
        entries.append({"src": norm, "dst": norm, "is_dir": is_dir, "bytes": sz})
    return entries


def _figure_companions(project: Path, stem: str) -> list[str]:
    """Return all live project-relative paths belonging to figure ``stem``."""
    proj = project.resolve()
    fdir = proj / "results" / "figures"
    if fdir.is_symlink() or not fdir.is_dir():
        raise FileNotFoundError("results/figures/ not found")
    rels: list[str] = []
    for ext in FIGURE_EXTS:
        p = fdir / f"{stem}{ext}"
        if p.exists() and not p.is_symlink() and p.is_file():
            rels.append(f"results/figures/{p.name}")
    for suf in FIGURE_SIDECARS:
        p = fdir / f"{stem}{suf}"
        if p.exists() and not p.is_symlink() and p.is_file():
            rels.append(f"results/figures/{p.name}")
    rdir = fdir / _fr.DIR / stem
    if rdir.exists() and not rdir.is_symlink() and rdir.is_dir():
        rels.append(f"results/figures/{_fr.DIR}/{stem}")
    if not rels:
        raise FileNotFoundError(f"figure not found in results/figures/: {stem}")
    return rels


def archive_figure(
    project,
    figure: str,
    *,
    bundle: str | None = None,
    title: str = "",
    note: str = "",
    by: str = "agent",
    plot_data: Iterable[str] | None = None,
) -> dict:
    """Archive a figure (all formats, check/caption sidecars, and review/ history) out of main view."""
    proj = Path(project).resolve()
    stem = _fr.validate_figure(figure)
    rels = _figure_companions(proj, stem)
    for pd_rel in (plot_data or ()):
        s = str(pd_rel).strip().replace("\\", "/").lstrip("/")
        if not s.startswith("results/figures/plot_data/"):
            s = f"results/figures/plot_data/{s.removeprefix('plot_data/')}"
        rels.append(s)

    bdir, man = _open_or_init_manifest(proj, bundle, title=title, note=note, by=by)
    entries = _move_entries_to_bundle(proj, bdir, rels)
    has_png = any(e["src"].lower().endswith(".png") and not e["is_dir"] for e in entries)
    item = {
        "id": _next_item_id(man),
        "kind": "figure",
        "name": stem,
        "has_png": has_png,
        "archived_at": _now(),
        "by": str(by or "agent").strip() or "agent",
        "note": str(note or "").strip(),
        "entries": entries,
    }
    man["items"].append(item)
    man["updated"] = item["archived_at"]
    _atomic_write_json(bdir / MANIFEST, man)
    _write_readme(bdir, man)
    return {"bundle": man["id"], "item": item}


def _normalize_table_rel(table_path: str) -> str:
    s = str(table_path or "").strip().replace("\\", "/").lstrip("/")
    if not s:
        raise ValueError("empty table path")
    if s.startswith("results/"):
        return s
    return f"results/tables/{s}"


def archive_table(
    project,
    table_path: str,
    *,
    bundle: str | None = None,
    title: str = "",
    note: str = "",
    by: str = "agent",
) -> dict:
    """Archive a single result table from ``results/tables/`` out of main view."""
    proj = Path(project).resolve()
    norm = _normalize_table_rel(table_path)
    src, norm = _safe_rel_in_results(proj, norm, allowed_prefixes=("results/tables/",))
    if not src.is_file():
        raise FileNotFoundError(f"table not found: {norm}")
    bdir, man = _open_or_init_manifest(proj, bundle, title=title, note=note, by=by)
    entries = _move_entries_to_bundle(proj, bdir, [norm])
    disp = norm.removeprefix("results/tables/")
    item = {
        "id": _next_item_id(man),
        "kind": "table",
        "name": disp,
        "archived_at": _now(),
        "by": str(by or "agent").strip() or "agent",
        "note": str(note or "").strip(),
        "entries": entries,
    }
    man["items"].append(item)
    man["updated"] = item["archived_at"]
    _atomic_write_json(bdir / MANIFEST, man)
    _write_readme(bdir, man)
    return {"bundle": man["id"], "item": item}


def archive_plot_data(
    project,
    rel_path: str,
    *,
    bundle: str | None = None,
    title: str = "",
    note: str = "",
    by: str = "agent",
) -> dict:
    """Archive a plot_data file from ``results/figures/plot_data/``."""
    proj = Path(project).resolve()
    s = str(rel_path or "").strip().replace("\\", "/").lstrip("/")
    if not s.startswith("results/"):
        s = f"results/figures/plot_data/{s.removeprefix('plot_data/')}"
    src, norm = _safe_rel_in_results(proj, s, allowed_prefixes=("results/figures/plot_data/",))
    if not src.is_file():
        raise FileNotFoundError(f"plot_data file not found: {norm}")
    bdir, man = _open_or_init_manifest(proj, bundle, title=title, note=note, by=by)
    entries = _move_entries_to_bundle(proj, bdir, [norm])
    disp = norm.removeprefix("results/figures/plot_data/")
    item = {
        "id": _next_item_id(man),
        "kind": "plot_data",
        "name": disp,
        "archived_at": _now(),
        "by": str(by or "agent").strip() or "agent",
        "note": str(note or "").strip(),
        "entries": entries,
    }
    man["items"].append(item)
    man["updated"] = item["archived_at"]
    _atomic_write_json(bdir / MANIFEST, man)
    _write_readme(bdir, man)
    return {"bundle": man["id"], "item": item}


def expand_patterns(project, patterns: Iterable[str], *, base_prefix: str = "") -> list[str]:
    """Expand relative paths or globs safely inside ``results/figures/`` or ``results/tables/``."""
    proj = Path(project).resolve()
    out: list[str] = []
    seen: set[str] = set()
    for raw in patterns:
        pat = str(raw or "").strip().replace("\\", "/").lstrip("/")
        if not pat:
            continue
        if base_prefix and not pat.startswith(base_prefix) and not pat.startswith("results/"):
            pat = base_prefix + pat
        if ".." in Path(pat).parts:
            raise ValueError(f"invalid pattern: {raw!r}")
        if any(ch in pat for ch in "*?["):
            matches = sorted(_glob.glob(str(proj / pat), recursive=True))
            if not matches:
                raise FileNotFoundError(f"pattern matched nothing: {pat}")
            for m in matches:
                mp = Path(m)
                if mp.is_symlink() or not mp.is_file():
                    continue
                rel = mp.resolve().relative_to(proj).as_posix()
                if rel not in seen:
                    seen.add(rel)
                    out.append(rel)
        else:
            if pat not in seen:
                seen.add(pat)
                out.append(pat)
    return out


def _cleanup_empty_dirs(path: Path, stop_at: Path) -> None:
    cur = path
    stop = stop_at.resolve()
    while cur != stop and cur.exists() and cur.is_dir():
        try:
            next(cur.iterdir())
            break
        except StopIteration:
            cur.rmdir()
            cur = cur.parent


def restore(
    project,
    bundle: str,
    *,
    item_id: str | None = None,
    overwrite: bool = False,
) -> dict:
    """Restore one item or an entire archive bundle back to its original live locations."""
    proj = Path(project).resolve()
    bid = validate_bundle_id(bundle)
    bdir = _bundle_dir(proj, bid, create=False)
    man = _load_manifest(bdir)
    if man is None:
        raise FileNotFoundError(f"archive bundle not found: {bid}")

    items = list(man.get("items") or [])
    if item_id is not None:
        iid = validate_item_id(item_id)
        targets = [it for it in items if it.get("id") == iid]
        if not targets:
            raise FileNotFoundError(f"item {iid} not found in archive bundle {bid}")
        remaining = [it for it in items if it.get("id") != iid]
    else:
        targets = items
        remaining = []

    # Pre-validate ALL entries before moving anything (all-or-nothing safety)
    moves: list[tuple[Path, Path, bool]] = []
    for it in targets:
        for e in it.get("entries") or []:
            src_rel = str(e.get("src") or "")
            dst_rel = str(e.get("dst") or src_rel)
            live_path, _ = _safe_rel_in_results(
                proj, src_rel, allowed_prefixes=("results/figures/", "results/tables/")
            )
            if ".." in Path(dst_rel).parts:
                raise ValueError(f"corrupt archive entry path: {dst_rel!r}")
            arch_path = bdir / Path(dst_rel)
            if arch_path.is_symlink() or not arch_path.exists():
                raise FileNotFoundError(f"archived file missing: {bid}/{dst_rel}")
            if arch_path.resolve() != arch_path:
                raise ValueError(f"archived file escapes bundle: {dst_rel}")
            if live_path.exists() and not overwrite:
                raise FileExistsError(f"destination already exists: {src_rel} (pass overwrite=True to replace)")
            moves.append((arch_path, live_path, bool(e.get("is_dir"))))

    # Execute restoration
    restored_files = 0
    for arch_path, live_path, _ in moves:
        live_path.parent.mkdir(parents=True, exist_ok=True)
        if live_path.exists() and overwrite:
            if live_path.is_dir():
                shutil.rmtree(live_path)
            else:
                live_path.unlink()
        shutil.move(str(arch_path), str(live_path))
        _cleanup_empty_dirs(arch_path.parent, bdir)
        restored_files += 1

    if remaining:
        man["items"] = remaining
        man["updated"] = _now()
        _atomic_write_json(bdir / MANIFEST, man)
        _write_readme(bdir, man)
    else:
        shutil.rmtree(bdir)
        aroot = archive_root(proj, create=False)
        if aroot.is_dir():
            try:
                next(aroot.iterdir())
            except StopIteration:
                aroot.rmdir()

    return {
        "bundle": bid,
        "restored_items": [it.get("id") for it in targets],
        "restored_names": [it.get("name") for it in targets],
        "n_items": len(targets),
        "n_entries": restored_files,
        "bundle_removed": not remaining,
    }


def list_archives(project) -> dict:
    """Return read-only summary of all archive bundles under ``results/_archive/``."""
    proj = Path(project)
    aroot = proj / "results" / DIR
    if aroot.is_symlink() or not aroot.is_dir():
        return {"bundles": [], "n_bundles": 0, "n_items": 0, "n_figures": 0, "n_tables": 0, "n_plot_data": 0}
    try:
        aroot_res = aroot.resolve()
        if aroot_res != (proj.resolve() / "results" / DIR):
            return {"bundles": [], "n_bundles": 0, "n_items": 0, "n_figures": 0, "n_tables": 0, "n_plot_data": 0}
    except OSError:
        return {"bundles": [], "n_bundles": 0, "n_items": 0, "n_figures": 0, "n_tables": 0, "n_plot_data": 0}

    bundles: list[dict] = []
    n_items = n_figs = n_tbls = n_pd = 0
    for entry in sorted(aroot.iterdir(), key=lambda p: p.name):
        if entry.is_symlink() or not entry.is_dir() or not _BUNDLE_RE.fullmatch(entry.name):
            continue
        man = _load_manifest(entry)
        if man is None:
            continue
        items_out: list[dict] = []
        for it in man.get("items") or []:
            kind = str(it.get("kind") or "other")
            entries = it.get("entries") or []
            has_png = bool(it.get("has_png")) or (
                kind == "figure"
                and any(str(e.get("src", "")).lower().endswith(".png") and not e.get("is_dir") for e in entries)
            )
            items_out.append({
                "id": it.get("id", ""),
                "kind": kind,
                "name": it.get("name", ""),
                "note": it.get("note", ""),
                "by": it.get("by", ""),
                "archived_at": it.get("archived_at", ""),
                "n_entries": len(entries),
                "bytes": sum(int(e.get("bytes") or 0) for e in entries),
                "has_png": has_png,
            })
            n_items += 1
            if kind == "figure":
                n_figs += 1
            elif kind == "table":
                n_tbls += 1
            elif kind == "plot_data":
                n_pd += 1
        bundles.append({
            "id": str(man.get("id") or entry.name),
            "title": str(man.get("title") or ""),
            "note": str(man.get("note") or ""),
            "created": str(man.get("created") or ""),
            "updated": str(man.get("updated") or ""),
            "by": str(man.get("by") or ""),
            "n_items": len(items_out),
            "n_figures": sum(1 for x in items_out if x["kind"] == "figure"),
            "n_tables": sum(1 for x in items_out if x["kind"] == "table"),
            "n_plot_data": sum(1 for x in items_out if x["kind"] == "plot_data"),
            "items": items_out,
        })
    bundles.sort(key=lambda b: b.get("updated") or b.get("created") or b["id"], reverse=True)
    return {
        "bundles": bundles,
        "n_bundles": len(bundles),
        "n_items": n_items,
        "n_figures": n_figs,
        "n_tables": n_tbls,
        "n_plot_data": n_pd,
    }


def safe_archived_png(project, bundle: str, item_id: str) -> Path | None:
    """Resolve an archived figure's PNG thumbnail safely, or return None."""
    try:
        proj = Path(project).resolve()
        bid = validate_bundle_id(bundle)
        iid = validate_item_id(item_id)
        bdir = _bundle_dir(proj, bid, create=False)
        man = _load_manifest(bdir)
        if man is None:
            return None
        it = next((x for x in (man.get("items") or []) if x.get("id") == iid), None)
        if it is None or it.get("kind") != "figure":
            return None
        png_entry = next(
            (e for e in (it.get("entries") or []) if not e.get("is_dir") and str(e.get("dst", "")).lower().endswith(".png")),
            None,
        )
        if png_entry is None:
            return None
        dst_rel = str(png_entry.get("dst") or "")
        if ".." in Path(dst_rel).parts:
            return None
        fp = bdir / Path(dst_rel)
        if fp.is_symlink() or not fp.is_file():
            return None
        fp_res = fp.resolve()
        fp_res.relative_to(bdir.resolve())
        return fp_res
    except (ValueError, OSError):
        return None


def archive_mtimes(project) -> list[float]:
    """Fast mtime scan of ``results/_archive/`` for notebook live-refresh polling."""
    aroot = Path(project) / "results" / DIR
    if aroot.is_symlink() or not aroot.is_dir():
        return []
    out: list[float] = []
    try:
        out.append(aroot.stat().st_mtime)
        for entry in aroot.iterdir():
            if entry.is_symlink() or not entry.is_dir():
                continue
            mf = entry / MANIFEST
            if mf.is_file() and not mf.is_symlink():
                out.append(mf.stat().st_mtime)
    except OSError:
        pass
    return out
