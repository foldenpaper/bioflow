"""Figure visual review: immutable version snapshots, spatial box annotations, and Figure Studio state.

    <project>/results/figures/review/<stem>/
        meta.json          current version, version history, active revision request
        comments.json      spatial box or whole-figure annotations (open / done / wontfix)
        versions/
            v001.png       immutable archived snapshot of each figure version
            v001.check.json    check_figure() output at that version (when present)
            v001.caption.md    figure caption at that version (when present)
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import shutil
import struct
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

DIR = "review"
STATUS = ("open", "done", "wontfix")
FORMATS = ("png", "pdf", "svg", "tif", "tiff")
DOWNLOAD_FORMATS = ("png", "pdf", "svg")
_MAX_PLOT_DATA_FALLBACK = 10
_MAX_PLOT_DATA_ROWS = 15
_MAX_SCRIPTS = 6
_MAX_SCRIPT_BYTES = 20 * 1024


def _now() -> str:
    from .notebook import TZ
    return datetime.now(ZoneInfo(TZ)).strftime("%Y-%m-%d %H:%M:%S")


def _ts(epoch: float) -> str:
    from .notebook import TZ
    return datetime.fromtimestamp(epoch, ZoneInfo(TZ)).strftime("%Y-%m-%d %H:%M:%S")


def validate_figure(name: str) -> str:
    """Validate and normalize a figure name/filename to its clean stem."""
    if not isinstance(name, str):
        raise ValueError("figure name must be a string")
    s = name.strip()
    if s.lower().endswith(".png"):
        s = s[:-4]
    if not s or s in (".", "..") or s.startswith(".") or "/" in s or "\\" in s or "\x00" in s:
        raise ValueError(f"invalid figure name: {name!r}")
    return s


# ---------------------------------------------------------------- path safety
def _real_subdir(parent: Path, name: str) -> Path | None:
    cand = parent / name
    if cand.is_symlink() or not cand.is_dir():
        return None
    try:
        res = cand.resolve(strict=True)
    except OSError:
        return None
    if res.parent != parent or res != cand:
        return None
    return res


def safe_figures_dir(project) -> Path | None:
    """Return resolved ``<project>/results/figures`` only when neither ``results`` nor ``figures`` is a symlink."""
    try:
        proj_root = Path(project).resolve(strict=True)
    except OSError:
        return None
    if not proj_root.is_dir():
        return None
    rdir = _real_subdir(proj_root, "results")
    if rdir is None:
        return None
    return _real_subdir(rdir, "figures")


def _safe_file_under(root: Path, parts: tuple[str, ...]) -> Path | None:
    if not parts:
        return None
    cur = root
    for part in parts:
        if not part or part in (".", "..") or "/" in part or "\\" in part or "\x00" in part or ":" in part:
            return None
        cur = cur / part
        if cur.is_symlink():
            return None
    try:
        fp = cur.resolve(strict=True)
    except OSError:
        return None
    if not fp.is_file() or fp != cur or not fp.is_relative_to(root):
        return None
    return fp


def safe_figure_file(project, *rel_parts: str) -> Path | None:
    """Resolve a regular file under ``results/figures`` with zero symlink or traversal escapes."""
    fdir = safe_figures_dir(project)
    if fdir is None:
        return None
    return _safe_file_under(fdir, rel_parts)


def safe_plot_data_file(project, rel_path: str) -> Path | None:
    """Resolve a CSV inside ``results/figures/plot_data`` safely."""
    raw = str(rel_path or "").strip()
    if not raw or "\\" in raw or "\x00" in raw or ":" in raw or raw.startswith("/"):
        return None
    for prefix in ("results/figures/plot_data/", "plot_data/"):
        if raw.startswith(prefix):
            raw = raw[len(prefix):]
            break
    raw = raw.strip("/")
    if not raw:
        return None
    fdir = safe_figures_dir(project)
    if fdir is None:
        return None
    pddir = _real_subdir(fdir, "plot_data")
    if pddir is None:
        return None
    fp = _safe_file_under(pddir, tuple(raw.split("/")))
    if fp is None or fp.suffix.lower() != ".csv":
        return None
    return fp


def safe_version_png(project, figure: str, v: int) -> Path | None:
    """Resolve an archived ``review/<stem>/versions/vNNN.png`` safely."""
    try:
        stem = validate_figure(figure)
        vn = int(v)
    except (TypeError, ValueError):
        return None
    if vn < 1:
        return None
    return safe_figure_file(project, DIR, stem, "versions", f"v{vn:03d}.png")


def _safe_review_dir(project, stem: str, *, create: bool = False) -> Path | None:
    """Return resolved ``results/figures/review/<stem>``, refusing any symlink component."""
    proj_root = Path(project).resolve()
    if create:
        for d in (proj_root / "results", proj_root / "results" / "figures"):
            if d.is_symlink():
                raise ValueError(f"refusing symlink directory: {d.name}")
            d.mkdir(parents=True, exist_ok=True)
    fdir = safe_figures_dir(proj_root)
    if fdir is None:
        return None
    rroot = fdir / DIR
    if rroot.is_symlink():
        if create:
            raise ValueError("refusing symlink review directory")
        return None
    if create:
        rroot.mkdir(parents=True, exist_ok=True)
    rroot_res = _real_subdir(fdir, DIR)
    if rroot_res is None:
        return None
    sdir = rroot_res / stem
    if sdir.is_symlink():
        if create:
            raise ValueError(f"refusing symlink figure review directory: {stem}")
        return None
    if create:
        sdir.mkdir(parents=True, exist_ok=True)
        vdir = sdir / "versions"
        if vdir.is_symlink():
            raise ValueError(f"refusing symlink versions directory: {stem}")
        vdir.mkdir(parents=True, exist_ok=True)
    return _real_subdir(rroot_res, stem)


# ---------------------------------------------------------------- low-level helpers
def _sha256(path: Path | None) -> str | None:
    if path is None or not path.is_file():
        return None
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _png_size(path: Path | None) -> tuple[int | None, int | None]:
    if path is None or not path.is_file():
        return None, None
    try:
        hdr = path.read_bytes()[:24]
    except OSError:
        return None, None
    if len(hdr) < 24 or hdr[:8] != b"\x89PNG\r\n\x1a\n" or hdr[12:16] != b"IHDR":
        return None, None
    w, h = struct.unpack(">II", hdr[16:24])
    return int(w), int(h)


def _read_json(path: Path | None, default):
    if path is None or not path.is_file():
        return default
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return default


def _write_json(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")


def _meta_path(rdir: Path) -> Path:
    return rdir / "meta.json"


def _comments_path(rdir: Path) -> Path:
    return rdir / "comments.json"


def normalize_box(box) -> dict | None:
    """Validate and normalize a figure region box ``{x, y, w, h}`` in ``[0, 1]``."""
    if box is None:
        return None
    if not isinstance(box, dict):
        raise ValueError("box must be an object with x, y, w, h")
    vals = {}
    for k in ("x", "y", "w", "h"):
        raw = box.get(k)
        if isinstance(raw, bool) or raw is None:
            raise ValueError(f"box.{k} must be a number")
        try:
            v = float(raw)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"box.{k} must be a number") from exc
        if not math.isfinite(v):
            raise ValueError(f"box.{k} must be finite")
        vals[k] = v
    x, y, w, h = vals["x"], vals["y"], vals["w"], vals["h"]
    if not (0.0 <= x <= 1.0 and 0.0 <= y <= 1.0):
        raise ValueError("box.x and box.y must be between 0 and 1")
    if not (0.005 <= w <= 1.0 and 0.005 <= h <= 1.0):
        raise ValueError("box.w and box.h must be between 0.005 and 1")
    if x + w > 1.005 or y + h > 1.005:
        raise ValueError("box extends outside the figure bounds")
    w = min(w, 1.0 - x)
    h = min(h, 1.0 - y)
    if w < 0.005 or h < 0.005:
        raise ValueError("box extends outside the figure bounds")
    return {
        "x": round(x, 4),
        "y": round(y, 4),
        "w": round(w, 4),
        "h": round(h, 4),
    }


def box_region_label(box: dict | None, zh: bool = False) -> str:
    """Human-readable 3x3 region label for a normalized box (or whole figure)."""
    if not box:
        return "整图" if zh else "whole figure"
    cx = float(box["x"]) + float(box["w"]) / 2.0
    cy = float(box["y"]) + float(box["h"]) / 2.0
    row = 0 if cy < 1.0 / 3.0 else (2 if cy > 2.0 / 3.0 else 1)
    col = 0 if cx < 1.0 / 3.0 else (2 if cx > 2.0 / 3.0 else 1)
    if zh:
        grid = (
            ("左上", "中上", "右上"),
            ("左中", "正中", "右中"),
            ("左下", "中下", "右下"),
        )
    else:
        grid = (
            ("top-left", "top-center", "top-right"),
            ("middle-left", "center", "middle-right"),
            ("bottom-left", "bottom-center", "bottom-right"),
        )
    return grid[row][col]


# ---------------------------------------------------------------- versioning
def meta(project, figure: str) -> dict:
    stem = validate_figure(figure)
    rdir = _safe_review_dir(project, stem, create=False)
    if rdir is None:
        return {}
    return _read_json(safe_figure_file(project, DIR, stem, "meta.json"), {})


def exists(project, figure: str) -> bool:
    m = meta(project, figure)
    return bool(m.get("versions"))


def ensure_baseline(project, figure: str, *, by: str = "bioflow", note: str = "initial figure") -> dict | None:
    """Archive ``<stem>.png`` as v001 when no version history exists yet."""
    stem = validate_figure(figure)
    cur_png = safe_figure_file(project, f"{stem}.png")
    if cur_png is None:
        return None
    m = meta(project, stem)
    if m.get("versions"):
        return m["versions"][-1]
    return snapshot(project, stem, by=by, note=note, clear_request=False)


def snapshot(
    project,
    figure: str,
    *,
    by: str = "bioflow",
    note: str = "",
    done=(),
    wontfix=(),
    replies: dict | None = None,
    force: bool = False,
    clear_request: bool = False,
) -> dict:
    """Record the current ``results/figures/<stem>.png`` as a new immutable version."""
    stem = validate_figure(figure)
    cur_png = safe_figure_file(project, f"{stem}.png")
    if cur_png is None:
        raise FileNotFoundError(f"results/figures/{stem}.png not found")

    done_ids = [str(x) for x in (done or ()) if str(x)]
    wontfix_ids = [str(x) for x in (wontfix or ()) if str(x)]
    reply_map = {str(k): str(v) for k, v in (replies or {}).items()}

    existing_comments = comments(project, stem)
    known_ids = {c["id"] for c in existing_comments}
    for cid in [*done_ids, *wontfix_ids, *reply_map]:
        if cid not in known_ids:
            raise KeyError(f"no comment {cid}")

    check_file = safe_figure_file(project, f"{stem}.check.json")
    cap_file = safe_figure_file(project, f"{stem}.caption.md")
    png_sha = _sha256(cur_png)
    check_sha = _sha256(check_file)

    rdir = _safe_review_dir(project, stem, create=True)
    assert rdir is not None
    m = _read_json(_meta_path(rdir), {}) or {
        "figure": stem,
        "filename": f"{stem}.png",
        "current": 0,
        "versions": [],
        "request": None,
    }
    versions = m.setdefault("versions", [])
    if (
        versions
        and not force
        and not done_ids
        and not wontfix_ids
        and not reply_map
        and versions[-1].get("png_sha256") == png_sha
        and versions[-1].get("check_sha256") == check_sha
    ):
        return versions[-1]

    v = int(m.get("current") or 0) + 1
    vdir = _real_subdir(rdir, "versions")
    if vdir is None:
        raise ValueError(f"invalid versions directory for {stem}")
    v_png = vdir / f"v{v:03d}.png"
    if v_png.is_symlink():
        raise ValueError(f"refusing symlink target {v_png.name}")
    shutil.copy2(cur_png, v_png)

    chk = _read_json(check_file, None)
    if check_file is not None:
        v_chk = vdir / f"v{v:03d}.check.json"
        if v_chk.is_symlink():
            raise ValueError(f"refusing symlink target {v_chk.name}")
        shutil.copy2(check_file, v_chk)

    if cap_file is not None:
        v_cap = vdir / f"v{v:03d}.caption.md"
        if v_cap.is_symlink():
            raise ValueError(f"refusing symlink target {v_cap.name}")
        shutil.copy2(cap_file, v_cap)

    w, h = _png_size(cur_png)
    entry = {
        "v": v,
        "at": _now(),
        "by": by,
        "note": note,
        "png_sha256": png_sha,
        "check_sha256": check_sha,
        "bytes": cur_png.stat().st_size,
        "width": w,
        "height": h,
        "style_version": chk.get("style_version") if isinstance(chk, dict) else None,
        "check_ok": chk.get("ok") if isinstance(chk, dict) else None,
        "n_issues": len(chk.get("issues") or []) if isinstance(chk, dict) else None,
        "has_check": check_file is not None,
        "has_caption": cap_file is not None,
        "addressed": done_ids + wontfix_ids,
    }
    versions.append(entry)
    m["figure"] = stem
    m["filename"] = f"{stem}.png"
    m["current"] = v
    if clear_request and m.get("request"):
        m["request"] = None
    _write_json(_meta_path(rdir), m)

    for cid in done_ids:
        set_comment(project, stem, cid, status="done", by=by, resolved_in=v)
    for cid in wontfix_ids:
        set_comment(project, stem, cid, status="wontfix", by=by, resolved_in=v)
    for cid, rep in reply_map.items():
        set_comment(project, stem, cid, reply=rep, by=by)

    return entry


# ---------------------------------------------------------------- comments
def comments(project, figure: str) -> list[dict]:
    stem = validate_figure(figure)
    fp = safe_figure_file(project, DIR, stem, "comments.json")
    data = _read_json(fp, [])
    return data if isinstance(data, list) else []


def open_comments(project, figure: str) -> list[dict]:
    return [c for c in comments(project, figure) if c.get("status") == "open"]


def add_comment(
    project,
    figure: str,
    text_: str,
    box: dict | None = None,
    *,
    label: str = "",
    by: str = "user",
) -> dict:
    stem = validate_figure(figure)
    body = str(text_ or "").strip()
    if not body:
        raise ValueError("comment text is required")
    norm_box = normalize_box(box)
    if ensure_baseline(project, stem) is None:
        raise FileNotFoundError(f"results/figures/{stem}.png not found")
    rdir = _safe_review_dir(project, stem, create=True)
    assert rdir is not None
    m = _read_json(_meta_path(rdir), {})
    items = comments(project, stem)
    n = max((int(c["id"][1:]) for c in items if str(c.get("id", "")).startswith("c") and c["id"][1:].isdigit()), default=0) + 1
    c = {
        "id": f"c{n}",
        "v": int(m.get("current") or 1),
        "box": norm_box,
        "label": str(label or "").strip(),
        "text": body,
        "at": _now(),
        "by": by,
        "status": "open",
        "reply": "",
    }
    items.append(c)
    _write_json(_comments_path(rdir), items)
    return c


def set_comment(
    project,
    figure: str,
    cid: str,
    *,
    status: str | None = None,
    reply: str | None = None,
    text_: str | None = None,
    label: str | None = None,
    by: str = "user",
    resolved_in: int | None = None,
) -> dict:
    stem = validate_figure(figure)
    rdir = _safe_review_dir(project, stem, create=False)
    if rdir is None:
        raise KeyError(cid)
    items = comments(project, stem)
    c = next((x for x in items if x.get("id") == cid), None)
    if c is None:
        raise KeyError(cid)
    m = _read_json(_meta_path(rdir), {})
    if status is not None:
        if status not in STATUS:
            raise ValueError(f"status must be one of {STATUS}")
        c["status"] = status
        if status == "open":
            c.pop("resolved_in", None)
            c.pop("resolved_at", None)
            c.pop("resolved_by", None)
        else:
            if resolved_in is not None:
                c["resolved_in"] = int(resolved_in)
            else:
                c.setdefault("resolved_in", int(m.get("current") or c.get("v") or 1))
            c["resolved_at"] = _now()
            c["resolved_by"] = by
    if reply is not None:
        c["reply"] = str(reply)
    if text_ is not None:
        cleaned = str(text_).strip()
        if not cleaned:
            raise ValueError("comment text is required")
        c["text"] = cleaned
    if label is not None:
        c["label"] = str(label).strip()
    _write_json(_comments_path(rdir), items)
    return c


def delete_comment(project, figure: str, cid: str) -> dict:
    stem = validate_figure(figure)
    rdir = _safe_review_dir(project, stem, create=False)
    if rdir is None:
        raise KeyError(cid)
    items = comments(project, stem)
    idx = next((i for i, x in enumerate(items) if x.get("id") == cid), None)
    if idx is None:
        raise KeyError(cid)
    removed = items.pop(idx)
    _write_json(_comments_path(rdir), items)
    return removed


def request_revision(project, figure: str, note: str = "") -> dict:
    stem = validate_figure(figure)
    if ensure_baseline(project, stem) is None:
        raise FileNotFoundError(f"results/figures/{stem}.png not found")
    rdir = _safe_review_dir(project, stem, create=True)
    assert rdir is not None
    m = _read_json(_meta_path(rdir), {})
    req = {
        "at": _now(),
        "comments": [c["id"] for c in open_comments(project, stem)],
        "note": str(note or "").strip(),
    }
    m["request"] = req
    _write_json(_meta_path(rdir), m)
    return req


# ---------------------------------------------------------------- listing & studio state (read-only)
def _is_safe_file_entry(entry: os.DirEntry) -> bool:
    try:
        return not entry.is_symlink() and entry.is_file(follow_symlinks=False)
    except OSError:
        return False


def _scan_review_files(fdir: Path) -> tuple[dict[str, dict[str, tuple[Path, float]]], list[float]]:
    """Single-pass scandir of ``results/figures/review/*/`` for meta.json and comments.json."""
    review_map: dict[str, dict[str, tuple[Path, float]]] = {}
    mtimes: list[float] = []
    rroot = _real_subdir(fdir, DIR)
    if rroot is None:
        return review_map, mtimes
    try:
        with os.scandir(rroot) as it:
            subdirs = [e for e in it if not e.is_symlink() and e.is_dir(follow_symlinks=False)]
    except OSError:
        return review_map, mtimes
    for sub in subdirs:
        sdir = _real_subdir(rroot, sub.name)
        if sdir is None:
            continue
        files: dict[str, tuple[Path, float]] = {}
        try:
            with os.scandir(sdir) as sit:
                for entry in sit:
                    if entry.name not in ("meta.json", "comments.json") or not _is_safe_file_entry(entry):
                        continue
                    try:
                        mt = entry.stat(follow_symlinks=False).st_mtime
                    except OSError:
                        continue
                    files[entry.name] = (Path(entry.path), mt)
                    mtimes.append(mt)
        except OSError:
            continue
        if files:
            review_map[sub.name] = files
    return review_map, mtimes


def has_figures(project) -> bool:
    """Fast single-pass check for whether ``results/figures/`` has any top-level PNG."""
    fdir = safe_figures_dir(project)
    if fdir is None:
        return False
    try:
        with os.scandir(fdir) as it:
            for entry in it:
                name = entry.name
                if name.startswith(".") or not name.lower().endswith(".png"):
                    continue
                if _is_safe_file_entry(entry):
                    return True
    except OSError:
        return False
    return False


def figures_mtimes(project) -> list[float]:
    """Fast single-pass mtimes for top-level figures/checks/captions and review JSONs."""
    fdir = safe_figures_dir(project)
    if fdir is None:
        return []
    mtimes: list[float] = []
    try:
        with os.scandir(fdir) as it:
            for entry in it:
                name = entry.name
                if name.startswith(".") or not name.lower().endswith((".png", ".check.json", ".caption.md")):
                    continue
                if not _is_safe_file_entry(entry):
                    continue
                try:
                    mtimes.append(entry.stat(follow_symlinks=False).st_mtime)
                except OSError:
                    continue
    except OSError:
        return []
    _, rev_mtimes = _scan_review_files(fdir)
    mtimes.extend(rev_mtimes)
    return mtimes


def scan_figures(project) -> tuple[list[dict], list[float]]:
    """Single-pass scan returning ``(list_figures(), figures_mtimes())`` without repeated resolves."""
    fdir = safe_figures_dir(project)
    if fdir is None:
        return [], []
    files: dict[str, tuple[Path, float]] = {}
    pngs: list[tuple[str, Path, float]] = []
    mtimes: list[float] = []
    try:
        with os.scandir(fdir) as it:
            for entry in it:
                name = entry.name
                if name.startswith(".") or not _is_safe_file_entry(entry):
                    continue
                try:
                    mt = entry.stat(follow_symlinks=False).st_mtime
                except OSError:
                    continue
                fp = Path(entry.path)
                files[name] = (fp, mt)
                lower = name.lower()
                if lower.endswith((".png", ".check.json", ".caption.md")):
                    mtimes.append(mt)
                if lower.endswith(".png"):
                    pngs.append((name, fp, mt))
    except OSError:
        return [], []

    review_map, rev_mtimes = _scan_review_files(fdir)
    mtimes.extend(rev_mtimes)

    pngs.sort(key=lambda item: item[0])
    out = []
    for name, png, png_mtime in pngs:
        stem = png.stem
        rev = review_map.get(stem, {})
        meta_entry = rev.get("meta.json")
        cmts_entry = rev.get("comments.json")
        chk_entry = files.get(f"{stem}.check.json")
        m = _read_json(meta_entry[0], {}) if meta_entry else {}
        if not isinstance(m, dict):
            m = {}
        vers = m.get("versions") or []
        cmts = _read_json(cmts_entry[0], []) if cmts_entry else []
        if not isinstance(cmts, list):
            cmts = []
        chk = _read_json(chk_entry[0], None) if chk_entry else None
        last_v = vers[-1] if vers else {}
        formats = [ext for ext in FORMATS if f"{stem}.{ext}" in files]
        n_open = sum(1 for c in cmts if c.get("status") == "open")
        n_closed = sum(1 for c in cmts if c.get("status") != "open")
        if isinstance(chk, dict):
            check_ok = chk.get("ok")
            n_issues = len(chk.get("issues") or [])
        else:
            check_ok = last_v.get("check_ok")
            n_issues = last_v.get("n_issues")
        out.append({
            "name": name,
            "stem": stem,
            "current": int(m.get("current") or 1),
            "n_versions": len(vers) if vers else 1,
            "open": n_open,
            "closed": n_closed,
            "request": m.get("request"),
            "check_ok": check_ok,
            "n_issues": n_issues,
            "formats": formats,
            "updated": last_v.get("at") or _ts(png_mtime),
        })
    return out, mtimes


def _top_level_pngs(fdir: Path) -> list[Path]:
    out = []
    for p in sorted(fdir.iterdir()):
        if p.is_symlink() or not p.is_file() or p.suffix.lower() != ".png":
            continue
        try:
            res = p.resolve(strict=True)
        except OSError:
            continue
        if res.parent == fdir and res == p:
            out.append(res)
    return out


def list_figures(project) -> list[dict]:
    """Read-only summary of every top-level PNG in ``results/figures/``."""
    return scan_figures(project)[0]


def _read_csv_preview(fp: Path, rel_path: str, *, stale: bool = False, note: str = "", inferred: bool = False) -> dict:
    rows: list[list[str]] = []
    n_rows = 0
    n_cols = 0
    truncated = False
    try:
        with fp.open("r", encoding="utf-8", errors="replace", newline="") as fh:
            reader = csv.reader(fh)
            for idx, row in enumerate(reader):
                if idx == 0:
                    n_cols = len(row)
                else:
                    n_rows += 1
                if idx < _MAX_PLOT_DATA_ROWS:
                    rows.append(row)
                else:
                    truncated = True
    except OSError as exc:
        return {
            "path": rel_path,
            "name": fp.name,
            "bytes": fp.stat().st_size if fp.exists() else 0,
            "n_rows": 0,
            "n_cols": 0,
            "rows": [],
            "truncated": False,
            "stale": stale,
            "note": note or str(exc),
            "inferred": inferred,
        }
    return {
        "path": rel_path,
        "name": fp.name,
        "bytes": fp.stat().st_size,
        "n_rows": n_rows,
        "n_cols": n_cols,
        "rows": rows,
        "truncated": truncated,
        "stale": stale,
        "note": note,
        "inferred": inferred,
    }


def _collect_plot_data(project: Path, stem: str, trace_node: dict) -> list[dict]:
    fdir = safe_figures_dir(project)
    if fdir is None:
        return []
    pddir = _real_subdir(fdir, "plot_data")
    if pddir is None:
        return []

    items: list[dict] = []
    seen_paths: set[str] = set()
    for node in trace_node.get("from") or []:
        rel = str(node.get("path") or "")
        if not rel or (node.get("kind") != "plot_data" and "/plot_data/" not in rel):
            continue
        fp = safe_plot_data_file(project, rel)
        if fp is None or rel in seen_paths:
            continue
        seen_paths.add(rel)
        items.append(_read_csv_preview(
            fp,
            rel,
            stale=bool(node.get("note")),
            note=str(node.get("note") or ""),
            inferred=False,
        ))
    if items:
        return items

    ds_cand = stem[len("Figure_"):] if stem.startswith("Figure_") else stem
    cand_files: list[Path] = []
    ds_dir = _real_subdir(pddir, ds_cand) if ds_cand and "/" not in ds_cand and "\\" not in ds_cand else None
    if ds_dir is not None:
        cand_files = sorted(ds_dir.glob("*.csv"))
    else:
        cand_files = sorted(pddir.glob("*.csv"))
    for p in cand_files[:_MAX_PLOT_DATA_FALLBACK]:
        rel = f"results/figures/plot_data/{p.relative_to(pddir).as_posix()}"
        fp = safe_plot_data_file(project, rel)
        if fp is None or rel in seen_paths:
            continue
        seen_paths.add(rel)
        items.append(_read_csv_preview(fp, rel, inferred=True))
    return items


def _collect_scripts(project: Path, stem: str) -> list[dict]:
    fdir = safe_figures_dir(project)
    if fdir is None:
        return []
    sdir = _real_subdir(fdir, "scripts")
    if sdir is None:
        return []
    py_files = [
        p for p in sorted(sdir.iterdir())
        if not p.is_symlink() and p.is_file() and p.suffix.lower() == ".py" and p.resolve() == p
    ]
    if not py_files:
        return []
    if len(py_files) <= 4:
        picked = py_files
    else:
        ds_cand = (stem[len("Figure_"):] if stem.startswith("Figure_") else stem).lower()
        stem_low = stem.lower()
        picked = [
            p for p in py_files
            if stem_low in p.stem.lower() or (ds_cand and ds_cand in p.stem.lower())
        ] or py_files
    out = []
    for p in picked[:_MAX_SCRIPTS]:
        try:
            raw = p.read_bytes()
        except OSError:
            continue
        truncated = len(raw) > _MAX_SCRIPT_BYTES
        code = raw[:_MAX_SCRIPT_BYTES].decode("utf-8", errors="replace")
        out.append({
            "name": p.name,
            "path": f"results/figures/scripts/{p.name}",
            "code": code,
            "truncated": truncated,
        })
    return out


def _version_artifacts(project: Path, stem: str, v_obj: dict, current_v: int, virtual: bool) -> tuple[dict | None, str]:
    vn = int(v_obj["v"])
    chk_file = None
    cap_file = None
    if not virtual:
        chk_file = safe_figure_file(project, DIR, stem, "versions", f"v{vn:03d}.check.json")
        cap_file = safe_figure_file(project, DIR, stem, "versions", f"v{vn:03d}.caption.md")
    if chk_file is None and (virtual or vn == current_v):
        chk_file = safe_figure_file(project, f"{stem}.check.json")
    if cap_file is None and (virtual or vn == current_v):
        cap_file = safe_figure_file(project, f"{stem}.caption.md")
    chk = _read_json(chk_file, None)
    cap = ""
    if cap_file is not None:
        try:
            cap = cap_file.read_text(encoding="utf-8")
        except OSError:
            cap = ""
    return chk if isinstance(chk, dict) else None, cap


def state(project, figure: str, v: int | None = None, compare: int | None = None) -> dict:
    """Read-only Figure Studio payload (creates zero files on disk)."""
    project = Path(project)
    stem = validate_figure(figure)
    fdir = safe_figures_dir(project)
    if fdir is None:
        raise FileNotFoundError(f"results/figures not found in {project}")

    cur_png = safe_figure_file(project, f"{stem}.png")
    rdir = _safe_review_dir(project, stem, create=False)
    m_disk = _read_json(safe_figure_file(project, DIR, stem, "meta.json"), {}) if rdir else {}
    versions = list(m_disk.get("versions") or [])
    if cur_png is None and not versions:
        raise FileNotFoundError(f"results/figures/{stem}.png not found")

    virtual = not versions
    cur_sha = _sha256(cur_png) if cur_png is not None else None
    if virtual:
        assert cur_png is not None
        st = cur_png.stat()
        w, h = _png_size(cur_png)
        chk0 = _read_json(safe_figure_file(project, f"{stem}.check.json"), None)
        cap0 = safe_figure_file(project, f"{stem}.caption.md")
        versions = [{
            "v": 1,
            "virtual": True,
            "at": _ts(st.st_mtime),
            "by": "bioflow",
            "note": "当前成图（尚未产生修订版本）",
            "png_sha256": cur_sha,
            "check_sha256": _sha256(safe_figure_file(project, f"{stem}.check.json")),
            "bytes": st.st_size,
            "width": w,
            "height": h,
            "style_version": chk0.get("style_version") if isinstance(chk0, dict) else None,
            "check_ok": chk0.get("ok") if isinstance(chk0, dict) else None,
            "n_issues": len(chk0.get("issues") or []) if isinstance(chk0, dict) else None,
            "has_check": isinstance(chk0, dict),
            "has_caption": cap0 is not None,
            "addressed": [],
        }]
        m = {
            "figure": stem,
            "filename": f"{stem}.png",
            "current": 1,
            "versions": versions,
            "request": None,
        }
    else:
        m = {
            "figure": m_disk.get("figure", stem),
            "filename": m_disk.get("filename", f"{stem}.png"),
            "current": int(m_disk.get("current") or versions[-1]["v"]),
            "versions": [
                dict(ver, archived=safe_version_png(project, stem, int(ver["v"])) is not None)
                for ver in versions
            ],
            "request": m_disk.get("request"),
        }

    cur_v = int(m["current"])
    sel_v = int(v) if v is not None else cur_v
    v_by_num = {int(ver["v"]): ver for ver in m["versions"]}
    if sel_v not in v_by_num:
        raise ValueError(f"unknown version v{sel_v:03d} for {stem}")
    sel_ver = v_by_num[sel_v]

    cmp_v: int | None = None
    cmp_ver = None
    cmp_check = None
    cmp_caption = ""
    if compare is not None:
        cmp_v = int(compare)
        if not (1 <= cmp_v <= cur_v) or cmp_v not in v_by_num:
            raise ValueError(f"unknown compare version v{cmp_v:03d} for {stem}")
        cmp_ver = v_by_num[cmp_v]
        cmp_check, cmp_caption = _version_artifacts(project, stem, cmp_ver, cur_v, virtual)

    chk, cap = _version_artifacts(project, stem, sel_ver, cur_v, virtual)
    raw_cmts = comments(project, stem)
    enriched_cmts = [
        dict(
            c,
            region_zh=box_region_label(c.get("box"), zh=True),
            region_en=box_region_label(c.get("box"), zh=False),
        )
        for c in raw_cmts
    ]
    formats = [
        {"ext": ext, "bytes": fp.stat().st_size}
        for ext in FORMATS
        if (fp := safe_figure_file(project, f"{stem}.{ext}")) is not None
    ]

    try:
        from . import provenance
        trace_node = provenance.trace(project, f"results/figures/{stem}.png")
    except Exception:  # noqa: BLE001
        trace_node = {"path": f"results/figures/{stem}.png", "recorded": False, "note": "无法读取溯源记录"}

    last_ver = m["versions"][-1]
    modified_since_snapshot = bool(
        not virtual and cur_sha and last_ver.get("png_sha256") and cur_sha != last_ver.get("png_sha256")
    )

    out = {
        "figure": stem,
        "filename": f"{stem}.png",
        "virtual": virtual,
        "meta": m,
        "v": sel_v,
        "version": sel_ver,
        "exists_on_disk": cur_png is not None,
        "disk_sha256": cur_sha,
        "modified_since_snapshot": modified_since_snapshot,
        "comments": enriched_cmts,
        "check": chk,
        "caption": cap,
        "formats": formats,
        "trace": trace_node,
        "plot_data": _collect_plot_data(project, stem, trace_node),
        "scripts": _collect_scripts(project, stem),
        "all_figures": list_figures(project),
    }
    if cmp_v is not None:
        out["compare"] = cmp_v
        out["compare_version"] = cmp_ver
        out["compare_check"] = cmp_check
        out["compare_caption"] = cmp_caption
    return out


def comments_text(project, figure: str | None = None, all_: bool = False) -> str:
    """Format figure review comments, spatial coordinates, check issues, and plot_data for agents."""
    project = Path(project)
    if figure is not None:
        stems = [validate_figure(figure)]
    else:
        stems = [f["stem"] for f in list_figures(project)]
        fdir = safe_figures_dir(project)
        if fdir is not None:
            rroot = _real_subdir(fdir, DIR)
            if rroot is not None:
                for p in sorted(rroot.iterdir()):
                    if not p.is_symlink() and p.is_dir() and p.name not in stems:
                        stems.append(p.name)

    sections: list[str] = []
    for stem in stems:
        try:
            st = state(project, stem)
        except FileNotFoundError:
            continue
        m = st["meta"]
        rows = st["comments"] if all_ else [c for c in st["comments"] if c.get("status") == "open"]
        if figure is None and not all_ and not rows and not m.get("request"):
            continue
        w = st["version"].get("width")
        h = st["version"].get("height")
        lines = [
            f"{stem}.png · current v{m['current']:03d} (results/figures/{stem}.png) · "
            f"{sum(1 for c in st['comments'] if c.get('status') == 'open')} open comment(s)"
        ]
        if m.get("request"):
            req = m["request"]
            lines.append(
                f"Revision requested by the user at {req['at']}."
                + (f" Note: {req['note']}" if req.get("note") else "")
            )
        for c in rows:
            lines.append("")
            lines.append(f"[{c['id']}] {c['status']} · made on v{int(c.get('v') or 1):03d} · {str(c.get('at', ''))[:16]} · by {c.get('by', 'user')}")
            box = c.get("box")
            if box:
                bx, by_, bw, bh = box["x"], box["y"], box["w"], box["h"]
                reg = f"{box_region_label(box, zh=False)} ({bx:.3f}, {by_:.3f}, {bw:.3f}×{bh:.3f})"
                if w and h:
                    x0, y0 = round(bx * w), round(by_ * h)
                    x1, y1 = round((bx + bw) * w), round((by_ + bh) * h)
                    reg += f" · px≈({x0},{y0})-({x1},{y1}) on {w}×{h}"
                lines.append(f"  region: {reg}")
            else:
                lines.append("  region: whole figure")
            if c.get("label"):
                lines.append(f"  label: {c['label']}")
            lines.append(f"  comment: {c['text']}")
            if c.get("reply"):
                lines.append(f"  reply: {c['reply']}")

        chk = st.get("check") or {}
        issues = chk.get("issues") or []
        if issues:
            lines.append("")
            lines.append(f"check.json issues ({len(issues)}):")
            for iss in issues:
                lines.append(f"  - {iss}")

        pds = st.get("plot_data") or []
        if pds:
            lines.append("")
            lines.append("plot_data:")
            for pd_item in pds:
                tag = " (inferred)" if pd_item.get("inferred") else ""
                stale = " [STALE]" if pd_item.get("stale") else ""
                lines.append(f"  - {pd_item['path']}{tag}{stale}")

        if rows or figure is not None:
            lines.append("")
            lines.append("After redrawing, record the new version:")
            lines.append(f'  python -m bioflow fig save "{project}" {stem} --done <ids> --reply <id>="..." --note "..."')
        sections.append("\n".join(lines))

    if not sections:
        return "no open figure comments"
    return "\n\n---\n\n".join(sections)
