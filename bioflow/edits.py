"""Edit log: what the user changed in the notebook page, with the text before and after.

The notebook page writes straight into the project files (todo.md, progress.md, plan.yaml,
decisions.yaml, datasets.yaml, paper/), which are not in git. Every save through the page
appends one line to the big project's `edits.jsonl`:

    {"n": 12, "at": "2026-11-29 15:02:11", "topic": "dss/neutrophil", "item": "待办",
     "where": "todo.md", "action": "修改", "before": "- [ ] 下载 GSE1", "after": "- [x] 下载 GSE1",
     "by": "user"}

Agents read what changed since they last looked before they start work:

    python -m bioflow edits <project>          # unread entries, then marks them read
    python -m bioflow edits <project> --peek   # show without marking
    python -m bioflow edits <project> --all    # the whole log

One read marker per agent name (`--agent`, default "agent") and per view (a sub-topic view
shows that topic plus the big project's shared items), kept in `edits_read.json`.
"""
from __future__ import annotations

import difflib
import json
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

FILE = "edits.jsonl"
READ = "edits_read.json"


def _program(project) -> Path:
    from .project import program_of
    return program_of(Path(project))


def _stamp() -> str:
    from .notebook import TZ
    return datetime.now(ZoneInfo(TZ)).strftime("%Y-%m-%d %H:%M:%S")


def _s(v) -> str:
    if v is None:
        return ""
    if isinstance(v, (dict, list)):
        return json.dumps(v, ensure_ascii=False, sort_keys=True)
    return str(v)


def load(project) -> list[dict]:
    f = _program(project) / FILE
    if not f.exists():
        return []
    out = []
    for line in f.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if line:
            try:
                out.append(json.loads(line))
            except json.JSONDecodeError:  # a hand-edited line; keep the rest readable
                continue
    return out


def record(project, item: str, before, after, action: str = "修改", where: str = "",
           by: str = "user", note: str = "") -> dict | None:
    """Append one entry. Nothing is written when before == after."""
    from .project import topic_id
    before, after = _s(before), _s(after)
    if before == after and action == "修改":
        return None
    prog = _program(project)
    items = load(prog)
    e = {"n": (items[-1].get("n", len(items)) if items else 0) + 1, "at": _stamp(),
         "topic": topic_id(project), "item": item, "where": where, "action": action,
         "before": before, "after": after, "by": by}
    if note:
        e["note"] = note
    with (prog / FILE).open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(e, ensure_ascii=False) + "\n")
    return e


def _view(project) -> str:
    from .project import is_subtopic, topic_id
    return topic_id(project) if is_subtopic(Path(project)) else "*"


def _mine(project, items: list[dict]) -> list[dict]:
    """A sub-topic sees its own entries and the big project's (shared ledger, shared decisions)."""
    v = _view(project)
    if v == "*":
        return items
    prog = _program(project).name
    return [e for e in items if e.get("topic") in (v, prog)]


def _marks(project) -> dict:
    f = _program(project) / READ
    return json.loads(f.read_text(encoding="utf-8")) if f.exists() else {}


def last_read(project, agent: str = "agent") -> int:
    return int(_marks(project).get(agent, {}).get(_view(project), 0))


def unread(project, agent: str = "agent") -> list[dict]:
    n = last_read(project, agent)
    return [e for e in _mine(project, load(project)) if e.get("n", 0) > n]


def mark_read(project, agent: str = "agent") -> int:
    items = load(project)
    n = items[-1].get("n", len(items)) if items else 0
    m = _marks(project)
    m.setdefault(agent, {})[_view(project)] = n
    (_program(project) / READ).write_text(json.dumps(m, ensure_ascii=False, indent=1), encoding="utf-8")
    return n


def recent(project, n: int = 40, agent: str = "agent") -> list[dict]:
    """Newest first, for the page; `unread` flags what no agent with that name has read yet."""
    seen = last_read(project, agent)
    return [dict(e, unread=e.get("n", 0) > seen) for e in reversed(_mine(project, load(project))[-n:])]


def diff(before: str, after: str) -> list[str]:
    """Line diff for multi-line text (plan text, paper paragraphs); empty for one-liners."""
    if "\n" not in before and "\n" not in after:
        return []
    return [l for l in difflib.unified_diff(before.splitlines(), after.splitlines(), "改前", "改后",
                                            lineterm="", n=1)][2:]


def text(entries: list[dict]) -> str:
    out = []
    for e in entries:
        head = f"#{e.get('n')} {e.get('at', '')[:16]} · {e.get('topic')} · {e.get('item')}"
        if e.get("where"):
            head += f"（{e['where']}）"
        head += f" · {e.get('action')}" + ("" if e.get("by", "user") == "user" else f" · by {e['by']}")
        out.append(head)
        d = diff(e.get("before", ""), e.get("after", ""))
        if d:
            out += ["    " + l for l in d]
        else:
            if e.get("before"):
                out.append(f"    改前: {e['before']}")
            if e.get("after"):
                out.append(f"    改后: {e['after']}")
        if e.get("note"):
            out.append(f"    备注: {e['note']}")
    return "\n".join(out)
