"""Data that lives outside the projects folder: registered by name, found again after a move.

Ledgers and scripts refer to big data folders at the top of Google Drive, e.g.
``MyDrive/CRLM_InSitu_Spatial/03_GSE312757_CosMx6K_CRLM/processed``. The first folder after
``MyDrive`` is the link name. ``<base>/_data_links.json`` (base = bioflow_projects) maps a name to
where that folder is now, relative to MyDrive::

    {"version": 1, "links": {"CRLM_InSitu_Spatial": "CRLM/CRLM_InSitu_Spatial"}}

A name with no entry is where it always was (``MyDrive/<name>``), so nothing has to be registered
until a folder moves. After moving one, ``python -m bioflow dev datalink find <name>`` looks for it
(through group folders, a few levels deep) and records the new place; ``check`` lists every
``source:`` in the ledgers whose folder cannot be found.

Scripts get paths with ``data_path("CRLM_InSitu_Spatial/03_…/processed")`` (a local or mounted
path) or ``remote_path(...)`` (``gdrive:CRLM/CRLM_InSitu_Spatial/…`` for rclone). On a Colab VM the
links file comes along with the project (bioflow.drive_sync.stage_in).
"""
from __future__ import annotations

import json
import os
import tempfile
from datetime import datetime, timezone
from pathlib import Path, PurePosixPath

LINKS = "_data_links.json"
FIND_DEPTH = 3
_PREFIXES = ("/content/drive/MyDrive/", "MyDrive/", "My Drive/", "我的云端硬盘/", "gdrive:")
_SKIP = {"bioflow_projects", "Colab Notebooks", "$RECYCLE.BIN"}


def _base(base=None) -> Path:
    if base is not None:
        return Path(base)
    from .project import default_base
    return default_base()


def mydrive(base=None) -> Path | None:
    """The MyDrive folder on this computer: $BIOFLOW_MYDRIVE, the Colab mount, or the parent of the
    projects base when that base is the Drive for Desktop bioflow_projects."""
    if os.environ.get("BIOFLOW_MYDRIVE"):
        return Path(os.environ["BIOFLOW_MYDRIVE"])
    colab = Path("/content/drive/MyDrive")
    if colab.is_dir():
        return colab
    b = _base(base)
    if b.name == "bioflow_projects" and ("CloudStorage" in b.parts or b.parent.name in ("My Drive", "我的云端硬盘")
                                         or "GoogleDrive" in str(b)):
        return b.parent
    return None


def split_ref(ref: str) -> tuple[str, str]:
    """'MyDrive/NAME/rest' (or '/content/drive/MyDrive/…', 'gdrive:…', 'NAME/rest') -> (NAME, rest)."""
    r = str(ref).replace("\\", "/").strip()
    if "/CloudStorage/GoogleDrive-" in r:  # a Mac mirror path: drop up to the MyDrive folder
        tail = r.split("/CloudStorage/GoogleDrive-", 1)[1].split("/", 2)
        r = tail[2] if len(tail) == 3 else ""
    for p in _PREFIXES:
        if r.startswith(p):
            r = r[len(p):]
            break
    parts = [x for x in r.split("/") if x]
    if not parts or any(x in (".", "..") for x in parts):
        raise ValueError(f"bad data reference {ref!r}")
    return parts[0], "/".join(parts[1:])


def is_drive_ref(ref) -> bool:
    r = str(ref or "").replace("\\", "/").strip()
    return r.startswith(_PREFIXES) or "/CloudStorage/GoogleDrive-" in r


def _valid_rel(rel: str) -> bool:
    p = PurePosixPath(rel)
    return bool(rel) and not p.is_absolute() and ".." not in p.parts and "\\" not in rel and ":" not in rel


def read_links(base=None) -> dict[str, str]:
    for f in (_base(base) / LINKS,):
        try:
            data = json.loads(f.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        links = data.get("links") if isinstance(data, dict) else None
        if isinstance(links, dict):
            return {k: v for k, v in links.items() if isinstance(k, str) and isinstance(v, str)
                    and "/" not in k and _valid_rel(v)}
    return {}


def _write_links(base, links: dict[str, str]) -> Path:
    base = _base(base)
    data = {"version": 1, "updated": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "note": "BioFlow：云盘根目录数据文件夹的原名 -> 现在的位置（相对 MyDrive）。",
            "links": dict(sorted(links.items()))}
    with tempfile.NamedTemporaryFile("w", dir=base, prefix=".bioflow-tmp-links-", suffix=".json",
                                     delete=False, encoding="utf-8") as fp:
        json.dump(data, fp, ensure_ascii=False, indent=1)
    os.replace(fp.name, base / LINKS)
    return base / LINKS


def current(name: str, base=None) -> str:
    """Where data folder `name` is now, relative to MyDrive."""
    return read_links(base).get(name, name)


def data_path(ref: str, base=None, *, heal: bool = True) -> Path:
    """Local path of a Drive data reference, following a moved folder. With heal (default), a
    folder that is missing and not registered is looked for once and registered when found in
    exactly one place."""
    name, rest = split_ref(ref)
    root = mydrive(base)
    if root is None:
        raise FileNotFoundError("找不到 MyDrive（设置 BIOFLOW_MYDRIVE，或在 Colab 挂载 Drive）")
    rel = current(name, base)
    p = root / rel
    if heal and not p.exists() and rel == name:
        hits = find(name, base)
        if len(hits) == 1:
            relink(name, hits[0], base)
            p = root / hits[0]
    return p / rest if rest else p


def remote_path(ref: str, base=None, remote: str = "gdrive") -> str:
    """rclone path of a Drive data reference, following the links file (no lookup on Drive)."""
    name, rest = split_ref(ref)
    rel = current(name, base)
    return f"{remote.rstrip(':')}:{rel}" + (f"/{rest}" if rest else "")


def find(name: str, base=None, depth: int = FIND_DEPTH) -> list[str]:
    """Folders named `name` under MyDrive, through other folders, at most `depth` levels down
    (bioflow_projects, Colab Notebooks and hidden folders are skipped). Relative to MyDrive."""
    root = mydrive(base)
    if root is None or "/" in name:
        return []
    out: list[str] = []

    def walk(d: Path, rel: PurePosixPath, level: int) -> None:
        try:
            with os.scandir(d) as it:
                dirs = sorted((e for e in it if e.is_dir(follow_symlinks=False)), key=lambda e: e.name)
        except OSError:
            return
        for e in dirs:
            if e.name.startswith((".", "_")) or (level == 0 and e.name in _SKIP):
                continue
            r = rel / e.name
            if e.name == name:
                out.append(r.as_posix())
                continue
            if level + 1 < depth:
                walk(Path(e.path), r, level + 1)

    walk(root, PurePosixPath(), 0)
    return out


def relink(name: str, new_rel: str, base=None) -> Path:
    """Record that data folder `name` now sits at `new_rel` (relative to MyDrive)."""
    new_rel = new_rel.replace("\\", "/").strip("/")
    if "/" in name or not name or not _valid_rel(new_rel):
        raise ValueError(f"bad link {name!r} -> {new_rel!r}")
    root = mydrive(base)
    if root is not None and not (root / new_rel).is_dir():
        raise FileNotFoundError(f"MyDrive/{new_rel} 不存在")
    links = read_links(base)
    if new_rel == name:
        links.pop(name, None)
    else:
        links[name] = new_rel
    return _write_links(base, links)


def _ledger_refs(folder: Path) -> list[tuple[str, str]]:
    """(dataset id, source) pairs of the Drive references in a project's ledgers (with topics)."""
    import yaml
    out = []
    files = [folder / "datasets.yaml"] + sorted((folder / "topics").glob("*/datasets.yaml"))
    for f in files:
        try:
            rows = yaml.safe_load(f.read_text(encoding="utf-8")) if f.is_file() else None
        except (OSError, yaml.YAMLError):
            continue
        if isinstance(rows, dict):
            rows = rows.get("datasets") or []
        for d in rows if isinstance(rows, list) else []:
            if isinstance(d, dict):
                for k in ("source", "path", "location"):
                    v = d.get(k)
                    if isinstance(v, str) and is_drive_ref(v):
                        out.append((str(d.get("id", "")), v))
    return out


def check(base=None, *, heal: bool = False) -> dict:
    """Every Drive reference in the ledgers and every registered link, with its state:
    ok, moved (found through a link), missing. heal=True records unique finds first."""
    from .locate import scan
    base = _base(base)
    root = mydrive(base)
    links = read_links(base)
    refs, missing_links = [], []
    for name, rel in links.items():
        if root is not None and not (root / rel).is_dir():
            missing_links.append({"name": name, "to": rel})
    sc = scan(base)
    for pid, rels in sorted(sc.projects.items()):
        for r in rels:
            for ds, src in _ledger_refs(base / r):
                try:
                    name, rest = split_ref(src)
                except ValueError:
                    refs.append({"project": pid, "dataset": ds, "source": src, "state": "bad"})
                    continue
                rel = links.get(name, name)
                state = "unknown"
                if root is not None:
                    target = root / rel / rest if rest else root / rel
                    if not (root / rel).exists() and rel == name and heal:
                        hits = find(name, base)
                        if len(hits) == 1:
                            relink(name, hits[0], base)
                            links[name] = rel = hits[0]
                            target = root / rel / rest if rest else root / rel
                    state = ("moved" if rel != name else "ok") if target.exists() else "missing"
                refs.append({"project": pid, "dataset": ds, "source": src, "now": f"MyDrive/{rel}" +
                             (f"/{rest}" if rest else ""), "state": state})
    return {"mydrive": str(root) if root else None, "links": links, "missing_links": missing_links,
            "refs": refs}

