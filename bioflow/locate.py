"""Where each project lives: a fixed project ID, a free folder location.

A project keeps three separate things:

- its ID (``id`` in its ``project.json``; old projects without one use their folder name), which
  run records, ``BIOFLOW_PROJECT``, sub-topic IDs and the notebook page refer to and which never
  changes;
- its title (``topic`` in ``project.json``), shown to people and free to change;
- its folder, which may sit directly in the projects base (``bioflow_projects/<folder>``) or inside
  group folders (``bioflow_projects/CRLM/空间转录组/<folder>``), and may be moved or renamed.

``locate(base, id)`` finds the folder: first the old flat place, then the index
``<base>/_index.json`` (id -> folder relative to base), then a fresh scan. A scan walks group
folders only: it stops at a project folder, never enters names starting with ``.`` or ``_`` or the
layout folders (``data``, ``results`` …), and goes at most ``MAX_DEPTH`` levels down, so it lists a
few dozen folders, never a project's data. Two folders with one ID raise
``DuplicateProjectError``: nothing is read from or written to either until one is removed.

Compute environments (Colab VM, SSH job folder) keep the flat layout ``<base>/<id>``: only the
Drive side knows the groups, and the transfer code maps between the two.
"""
from __future__ import annotations

import json
import os
import re
import tempfile
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path, PurePosixPath

INDEX = "_index.json"
MAX_DEPTH = 4
NOTE_FILES = ("datasets.yaml", "progress.md", "todo.md")
# Folders inside a project, never group folders: a scan never descends into them.
RESERVED = frozenset({"topics", "data", "results", "report", "literature", "scripts", "notebooks",
                      "logs", "figures", "tables", "env", "runs"})
_ID_RE = re.compile(r"[^\s/\\:*?\"<>|\x00-\x1f][^/\\:*?\"<>|\x00-\x1f]*")


class DuplicateProjectError(RuntimeError):
    """Two folders carry the same project ID; nothing may be written until one is removed."""

    def __init__(self, pid: str, paths):
        self.pid, self.paths = pid, [str(p) for p in paths]
        super().__init__(f"课题 ID {pid!r} 同时出现在 {len(self.paths)} 个文件夹，已停止读写："
                         + "；".join(self.paths) + "。请合并或删掉多余的一份，再运行 python -m bioflow dev locate --check。")


class ProjectNotFound(FileNotFoundError):
    pass


def is_project_dir(p) -> bool:
    p = Path(p)
    try:
        return p.is_dir() and ((p / "project.json").exists() or any((p / f).exists() for f in NOTE_FILES))
    except OSError:
        return False


def valid_id(pid: str) -> bool:
    pid = str(pid or "")
    return bool(_ID_RE.fullmatch(pid)) and not pid.startswith((".", "_")) and pid not in (".", "..") \
        and pid == pid.strip()


def check_id(pid: str) -> str:
    if not valid_id(pid):
        raise ValueError(f"bad project id {pid!r}")
    return pid


def read_id(folder) -> str:
    """The project ID of a project folder: project.json `id`, else the folder name."""
    folder = Path(folder)
    f = folder / "project.json"
    if f.is_file():
        try:
            pid = json.loads(f.read_text(encoding="utf-8")).get("id")
        except (OSError, ValueError, AttributeError):
            pid = None
        if isinstance(pid, str) and valid_id(pid):
            return pid
    return folder.name


@dataclass
class Scan:
    projects: dict[str, list[str]] = field(default_factory=dict)   # id -> folders (relative, posix)
    groups: list[str] = field(default_factory=list)               # group folders (relative, posix)

    def duplicates(self) -> dict[str, list[str]]:
        return {k: v for k, v in self.projects.items() if len(v) > 1}

    def unique(self) -> dict[str, str]:
        return {k: v[0] for k, v in self.projects.items() if len(v) == 1}

    def used_groups(self) -> list[str]:
        """Group folders that hold at least one project (a stray non-project folder is not a group)."""
        used = {str(PurePosixPath(r).parent) for rs in self.projects.values() for r in rs}
        return [g for g in self.groups if any(u == g or u.startswith(g + "/") for u in used)]


def scan(base, max_depth: int = MAX_DEPTH) -> Scan:
    """Every project folder under base, through group folders, without entering projects."""
    base = Path(base)
    out = Scan()

    def walk(d: Path, rel: PurePosixPath, depth: int) -> None:
        try:
            with os.scandir(d) as it:
                entries = sorted((e for e in it if e.is_dir(follow_symlinks=False)), key=lambda e: e.name)
        except OSError:
            return
        for e in entries:
            if e.name.startswith((".", "_")):
                continue
            p, r = Path(e.path), rel / e.name
            if is_project_dir(p):
                out.projects.setdefault(read_id(p), []).append(r.as_posix())
            elif e.name in RESERVED or depth + 1 >= max_depth:
                continue
            else:
                out.groups.append(r.as_posix())
                walk(p, r, depth + 1)

    if base.is_dir():
        walk(base, PurePosixPath(), 0)
    return out


def read_index(base) -> dict[str, str]:
    f = Path(base) / INDEX
    try:
        data = json.loads(f.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    projects = data.get("projects") if isinstance(data, dict) else None
    if not isinstance(projects, dict):
        return {}
    out = {}
    for k, v in projects.items():
        if isinstance(k, str) and isinstance(v, str) and valid_id(k) and _safe_rel(v):
            out[k] = v
    return out


def _safe_rel(rel: str) -> bool:
    p = PurePosixPath(rel)
    return bool(rel) and not p.is_absolute() and ".." not in p.parts and "\\" not in rel and ":" not in rel


def write_index(base, mapping: dict[str, str]) -> bool:
    """Write <base>/_index.json if its content changed. Returns True when written. A base that is
    not writable (a read-only snapshot) is left alone."""
    base = Path(base)
    if read_index(base) == mapping and (base / INDEX).is_file():
        return False
    data = {"version": 1, "updated": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "note": "BioFlow 自动维护：课题 ID -> 课题文件夹（相对 bioflow_projects）。可以删除，会自动重建。",
            "projects": dict(sorted(mapping.items()))}
    try:
        with tempfile.NamedTemporaryFile("w", dir=base, prefix=".bioflow-tmp-index-", suffix=".json",
                                         delete=False, encoding="utf-8") as fp:
            json.dump(data, fp, ensure_ascii=False, indent=1)
        os.replace(fp.name, base / INDEX)
        return True
    except OSError:
        try:
            Path(fp.name).unlink(missing_ok=True)  # type: ignore[possibly-undefined]
        except (OSError, NameError):
            pass
        return False


def refresh(base) -> Scan:
    """Scan and bring the index up to date (IDs found twice are left out of the index)."""
    sc = scan(base)
    if Path(base).is_dir():
        write_index(base, sc.unique())
    return sc


def _is(p: Path, pid: str) -> bool:
    return is_project_dir(p) and read_id(p) == pid


def locate(base, pid: str, *, must_exist: bool = True) -> Path:
    """The folder of project `pid` under base. Not found: ProjectNotFound, or (must_exist=False)
    the flat place base/pid where a new project would go. Two folders: DuplicateProjectError."""
    base = Path(base)
    check_id(pid)
    flat = base / pid
    rel = read_index(base).get(pid)
    if rel is not None:  # known: check the old flat place and the indexed one (catches a re-created flat copy)
        hits = [flat] if _is(flat, pid) else []
        if rel != pid and _is(base / rel, pid):
            hits.append(base / rel)
        if len(hits) > 1:
            raise DuplicateProjectError(pid, hits)
        if hits:
            return hits[0]
    # not indexed yet, moved, or left out of the index because it is duplicated: scan once
    found = refresh(base).projects.get(pid, [])
    if len(found) > 1:
        raise DuplicateProjectError(pid, [base / r for r in found])
    if found:
        return base / found[0]
    if must_exist:
        raise ProjectNotFound(f"project {pid!r} not found under {base}")
    return flat


def relpath(base, pid: str) -> str:
    """The project's folder relative to base (posix), e.g. 'CRLM/crlm_insitu_mechanobiology'."""
    return locate(base, pid).relative_to(Path(base)).as_posix()


def group_of(base, folder) -> str:
    """The group path of a project folder ('' when it sits directly in base)."""
    try:
        rel = Path(folder).relative_to(Path(base))
    except ValueError:
        return ""
    return PurePosixPath(*rel.parts[:-1]).as_posix() if len(rel.parts) > 1 else ""


def stamp_ids(base, dry_run: bool = False) -> list[str]:
    """Write `id` (the current folder name) into every project.json that has none, so a project
    keeps its ID when its folder is later renamed. Projects without project.json get a minimal one.
    Returns the IDs stamped."""
    base = Path(base)
    done = []
    sc = scan(base)
    for pid, rels in sorted(sc.projects.items()):
        if len(rels) > 1:
            continue
        folder = base / rels[0]
        f = folder / "project.json"
        meta = {}
        if f.is_file():
            try:
                meta = json.loads(f.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                continue
            if not isinstance(meta, dict) or meta.get("id"):
                continue
        if not valid_id(folder.name):
            continue
        done.append(pid)
        if dry_run:
            continue
        meta = {"id": folder.name, **meta}
        tmp = f.with_name(".bioflow-tmp-project.json")
        tmp.write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
        os.replace(tmp, f)
    if not dry_run:
        refresh(base)
    return done


def check(base) -> dict:
    """Read-only self-check of the project layout: duplicates, folders whose name differs from
    their ID (fine, reported for information), projects with no stamped ID (they lose their ID if
    renamed), index entries that point nowhere."""
    base = Path(base)
    sc = scan(base)
    idx = read_index(base)
    renamed, unstamped = [], []
    for pid, rels in sorted(sc.projects.items()):
        for r in rels:
            f = base / r / "project.json"
            stamped = False
            if f.is_file():
                try:
                    stamped = bool(json.loads(f.read_text(encoding="utf-8")).get("id"))
                except (OSError, ValueError, AttributeError):
                    pass
            if not stamped:
                unstamped.append(pid)
            if PurePosixPath(r).name != pid:
                renamed.append({"id": pid, "folder": r})
    stale = {k: v for k, v in idx.items() if k not in sc.projects or v not in sc.projects[k]}
    return {"base": str(base), "projects": sc.unique(), "groups": sc.used_groups(),
            "duplicates": sc.duplicates(), "renamed": renamed, "unstamped": sorted(set(unstamped)),
            "stale_index": stale}
