"""Decision log: what the pipeline decided, what it told the user, what it waits for.

Three levels (user rule, 2026-11-28: "default automatic, ask only for exceptions"):

- auto    routine choices made from the data (threshold computed, method picked by a rule).
          Recorded only.
- notify  the pipeline goes on with the recommended option and tells the user, who can change
          it afterwards (mt cap at its ceiling, a sample loses > 30 % of cells).
- ask     the pipeline pauses that dataset until the user picks an option (condition fully
          confounded with batch, samples do not match their files, result contradicts the
          stated hypothesis).

Each project keeps `decisions.yaml` (a list, newest last). A decision has a stable `key`, so a
re-run finds an earlier answer instead of asking again. The notebook shows pending `ask` items
with their options; picking one calls `resolve()`, and `bioflow run` continues from there.
Agents relay open items to the user (`python -m bioflow decisions <project>`), and the report
appends the log.
"""
from __future__ import annotations

from datetime import datetime
from pathlib import Path

import yaml
from filelock import FileLock

from .state_files import write_text

LEVELS = ("auto", "notify", "ask")
FILE = "decisions.yaml"


class DecisionPending(Exception):
    """Raised inside a recipe when an `ask` decision has no answer yet; the dataset pauses."""

    def __init__(self, decision: dict):
        super().__init__(f"waiting for the user: {decision['title']}")
        self.decision = decision


# Decisions about the data itself (a sample that cannot be read, QC of a sample, batch and
# condition confounded, doublets) are shared by every topic of a program, so a sub-topic writes
# them into the program's decisions.yaml and sees the program's answers; everything else (method
# choices, hypotheses) stays in the topic's own file.
SHARED_KINDS = ("sample", "qc", "batch_confounded", "doublets")


def is_shared(key: str) -> bool:
    parts = str(key).split(":")
    return len(parts) > 1 and parts[1] in SHARED_KINDS


def _path(project) -> Path:
    return Path(project) / FILE


def _file_for(project, key: str) -> Path:
    from .project import program_of
    return _path(program_of(project) if is_shared(key) else project)


def _read(f: Path) -> list[dict]:
    return (yaml.safe_load(f.read_text(encoding="utf-8")) or []) if f.exists() else []


def _write(f: Path, items: list[dict]) -> None:
    write_text(f, yaml.safe_dump(items, sort_keys=False, allow_unicode=True, width=100))


def load(project) -> list[dict]:
    """The topic's decisions plus, for a sub-topic, the program's shared ones."""
    from .project import program_of
    own = _read(_path(project))
    prog = program_of(project)
    if prog == Path(project):
        return own
    shared = [d for d in _read(_path(prog)) if is_shared(d.get("key", ""))]
    return sorted(shared + [d for d in own if not is_shared(d.get("key", ""))], key=lambda d: d.get("time") or "")


def _now() -> str:
    return datetime.now().astimezone().isoformat(timespec="seconds")


def find(project, key: str) -> dict | None:
    hits = [d for d in load(project) if d.get("key") == key]
    return hits[-1] if hits else None


def record(project, key: str, level: str, title: str, detail: str = "", dataset: str | None = None,
           step: str | None = None, options: list[dict] | None = None, recommended: str | None = None,
           chosen: str | None = None) -> dict:
    """Add or update a decision. `options`: [{id, label, consequence}].

    auto/notify are decided now (chosen = given or recommended). ask stays `pending` unless an
    earlier answer with the same key exists, which is kept (a re-run does not ask twice).
    """
    if level not in LEVELS:
        raise ValueError(f"level must be one of {LEVELS}")
    from . import provenance
    clean_title = provenance.safe_text(title)
    clean_detail = provenance.safe_text(detail)
    clean_options = provenance.redact_secrets(options or [])
    f = _file_for(project, key)
    with FileLock(str(f) + ".lock", timeout=30):
        items = _read(f)
        old = next((d for d in reversed(items) if d.get("key") == key), None)
        if old is not None and old.get("status") == "resolved":
            return old  # the user already answered; their answer stands
        d = {"key": key, "time": _now(), "level": level, "dataset": dataset, "step": step,
             "title": clean_title, "detail": clean_detail, "options": clean_options, "recommended": recommended}
        if level == "ask":
            d.update(status="pending", chosen=None, by=None)
        else:
            d.update(status="done", chosen=chosen or recommended, by="agent")
        if old is not None:
            i = items.index(old)
            merged = {**old, **d}
            if "note" in merged and merged["note"] is not None:
                merged["note"] = provenance.safe_text(merged["note"])
            items[i] = d = merged
        else:
            items.append(d)
        _write(f, items)
        return d


def ask(project, key: str, title: str, options: list[dict], recommended: str, detail: str = "",
        dataset: str | None = None, step: str | None = None) -> str:
    """Return the chosen option id, or raise DecisionPending (after logging) if none yet."""
    d = record(project, key, "ask", title, detail, dataset, step, options, recommended)
    if d.get("status") == "resolved":
        return d["chosen"]
    raise DecisionPending(d)


def notify(project, key: str, title: str, detail: str = "", dataset=None, step=None,
           options=None, recommended=None) -> dict:
    return record(project, key, "notify", title, detail, dataset, step, options, recommended)


def auto(project, key: str, title: str, detail: str = "", dataset=None, step=None, chosen=None) -> dict:
    return record(project, key, "auto", title, detail, dataset, step, chosen=chosen)


def resolve(project, key: str, chosen: str, by: str = "user", note: str = "") -> dict:
    """The user's answer (notebook click or relayed reply). Also re-decides a notify item."""
    f = _file_for(project, key)
    with FileLock(str(f) + ".lock", timeout=30):
        items = _read(f)
        d = next((x for x in reversed(items) if x.get("key") == key), None)
        if d is None:
            raise KeyError(key)
        ids = [o["id"] for o in d.get("options", [])]
        if ids and chosen not in ids:
            raise ValueError(f"{chosen!r} is not one of {ids}")
        d.update(status="resolved", chosen=chosen, by=by, resolved_at=_now())
        if note:
            from . import provenance
            d["note"] = provenance.safe_text(note)
        _write(f, items)
        return d


def reopen(project, key: str) -> dict:
    """Ask again: the user said they fixed it, but the check still finds the problem."""
    f = _file_for(project, key)
    with FileLock(str(f) + ".lock", timeout=30):
        items = _read(f)
        d = next((x for x in reversed(items) if x.get("key") == key), None)
        if d is None:
            raise KeyError(key)
        d.update(status="pending", chosen=None, by=None, reopened=_now())
        _write(f, items)
        return d


def pending(project) -> list[dict]:
    return [d for d in load(project) if d.get("level") == "ask" and d.get("status") == "pending"]


def unseen_notices(project) -> list[dict]:
    """notify items the user has not acknowledged yet (agents relay these after a run)."""
    return [d for d in load(project) if d.get("level") == "notify" and not d.get("seen")]


def mark_seen(project, keys=None) -> None:
    from .project import program_of
    files = {_path(project)} | ({_path(program_of(project))} if program_of(project) != Path(project) else set())
    for f in files:
        with FileLock(str(f) + ".lock", timeout=30):
            items = _read(f)
            if not items:
                continue
            own = f == _path(project)
            for d in items:
                if d.get("level") == "notify" and (keys is None or d["key"] in keys) and (own or is_shared(d["key"])):
                    d["seen"] = True
            _write(f, items)


def summary_text(project) -> str:
    """Plain text an agent can paste to the user: what needs a choice, what was done anyway."""
    lines = []
    for d in pending(project):
        opts = "; ".join(f"{o['id']}: {o['label']}" + (" (recommended)" if o["id"] == d.get("recommended") else "")
                         for o in d.get("options", []))
        lines.append(f"[needs your choice] {d.get('dataset') or ''} {d['title']}. {d.get('detail', '')} Options: {opts}")
    for d in unseen_notices(project):
        lines.append(f"[done, you can change it] {d.get('dataset') or ''} {d['title']}. {d.get('detail', '')}")
    return "\n".join(lines)


def report_section(project) -> str:
    """Markdown table for the report appendix."""
    items = load(project)
    if not items:
        return ""
    label = {"auto": "automatic", "notify": "done, user informed", "ask": "user decision"}
    rows = ["| Dataset | Step | Decision | Level | Choice | By |", "|---|---|---|---|---|---|"]
    for d in items:
        opt = {o["id"]: o["label"] for o in d.get("options", [])}
        ch = d.get("chosen")
        ch = opt.get(ch, ch) if ch else ("pending" if d.get("status") == "pending" else "")
        rows.append(f"| {d.get('dataset') or ''} | {d.get('step') or ''} | {d['title']} | "
                    f"{label[d['level']]} | {ch} | {d.get('by') or ''} |")
    return "\n".join(rows)
