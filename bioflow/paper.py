"""Manuscript drafting with the user's comments: draft → comment → revise, every version kept.

    <topic>/paper/
        versions/v001.md, v002.md …   every version, never overwritten
        paper.json                    title, current version, history (who, when, note, comments addressed),
                                      revision request (the user pressed "让 AI 按批注修改")
        comments.json                 the user's comments: anchor (paragraph + quoted text), text,
                                      status open / done / wontfix, the agent's reply, version that resolved it

The first version is built from the topic's report (report/report.md, drafted by `bioflow report draft`)
and rearranged as a paper: Title, Abstract, Introduction, Results, Discussion, Methods, Data
availability, Figure legends, References. Prose the data cannot write is marked
`<!-- AGENT: ... -->` for the agent to finish.

Any agent revises with the CLI (skills/paper.md):

    python -m bioflow paper comments <topic>            # open comments with their paragraph
    python -m bioflow paper path <topic>                # current version file, copy it and edit
    python -m bioflow paper save <topic> new.md --done c1,c2 --reply c3="不改：…" --note "按批注改"
    python -m bioflow paper check <topic>               # numbers, directions, units, open AGENT items
    python -m bioflow paper export <topic> --to docx

A paragraph is a block of text between blank lines; a heading is its own paragraph.
"""
from __future__ import annotations

import difflib
import json
import re
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

DIR = "paper"
STATUS = ("open", "done", "wontfix")
SECTIONS = ["Abstract", "Introduction", "Results", "Discussion", "Methods", "Data availability",
            "Figure legends", "References"]


def _now() -> str:
    from .notebook import TZ
    return datetime.now(ZoneInfo(TZ)).strftime("%Y-%m-%d %H:%M:%S")


def folder(project) -> Path:
    return Path(project) / DIR


def _meta_path(project) -> Path:
    return folder(project) / "paper.json"


def exists(project) -> bool:
    return _meta_path(project).exists()


def meta(project) -> dict:
    f = _meta_path(project)
    return json.loads(f.read_text(encoding="utf-8")) if f.exists() else {}


def _write_meta(project, m: dict) -> None:
    _meta_path(project).write_text(json.dumps(m, ensure_ascii=False, indent=1), encoding="utf-8")


def comments(project) -> list[dict]:
    f = folder(project) / "comments.json"
    return json.loads(f.read_text(encoding="utf-8")) if f.exists() else []


def _write_comments(project, items: list[dict]) -> None:
    (folder(project) / "comments.json").write_text(json.dumps(items, ensure_ascii=False, indent=1),
                                                    encoding="utf-8")


def version_path(project, v: int | None = None) -> Path:
    v = v or meta(project)["current"]
    return folder(project) / "versions" / f"v{int(v):03d}.md"


def text(project, v: int | None = None) -> str:
    return version_path(project, v).read_text(encoding="utf-8")


# ---------------------------------------------------------------- paragraphs
def paragraphs(md: str) -> list[str]:
    """Blocks between blank lines; a heading line is a block of its own."""
    out, buf = [], []
    for line in md.replace("\r", "").split("\n"):
        if not line.strip():
            if buf:
                out.append("\n".join(buf))
                buf = []
        elif re.match(r"^#{1,6}\s", line):
            if buf:
                out.append("\n".join(buf))
                buf = []
            out.append(line)
        else:
            buf.append(line)
    if buf:
        out.append("\n".join(buf))
    return out


def join(paras: list[str]) -> str:
    return "\n\n".join(p.strip("\n") for p in paras) + "\n"


def _split_lines(md: str) -> str:
    """One paragraph per sentence line, so each result can be commented on its own: the report
    writes one finding per line. Tables and lists stay whole; AGENT markers get their own block."""
    out = []
    for block in paragraphs(md):
        group, kind = [], None
        for line in block.split("\n"):
            k = ("table" if line.startswith("|") else "list" if re.match(r"^\s*([-*]|\d+\.)\s", line)
                 else "cont" if kind == "list" and re.match(r"^\s{2,}\S", line) else "line")
            if k == "cont":
                group.append(line)
                continue
            if group and (k != kind or k == "line"):
                out.append("\n".join(group))
                group = []
            group.append(line)
            kind = k
        if group:
            out.append("\n".join(group))
    return join(out)


def anchor(c: dict, paras: list[str], v: int) -> int | None:
    """Where a comment sits in version v: the paragraph holding its quote, else its own paragraph
    if it was made on this version, else None (the text it pointed at is gone)."""
    q = (c.get("quote") or "").strip()
    if q:
        hits = [i for i, p in enumerate(paras) if q in p]
        if hits:
            return min(hits, key=lambda i: abs(i - int(c.get("para", 0))))
    if c.get("v") == v and 0 <= int(c.get("para", -1)) < len(paras):
        return int(c["para"])
    return None


# ---------------------------------------------------------------- draft from the report
def _sections(md: str) -> tuple[str, dict[str, str]]:
    title, secs, cur = "", {}, None
    for line in md.split("\n"):
        m = re.match(r"^#\s+(.*)", line)
        if m and not title:
            title = m.group(1).strip()
            continue
        m = re.match(r"^##\s+(?:\d+\.\s*)?(.*)", line)
        if m:
            cur = m.group(1).strip().lower()
            secs[cur] = ""
            continue
        if cur is not None:
            secs[cur] += line + "\n"
    return title, {k: v.strip() for k, v in secs.items()}


def _pick(secs: dict, *names) -> str:
    for n in names:
        for k, v in secs.items():
            if k.startswith(n):
                return v
    return ""


def _legends(results: str) -> tuple[str, list[str]]:
    """Move figure images and their italic captions out of Results into Figure legends."""
    keep, legends = [], []
    for p in paragraphs(results):
        if p.startswith("!["):
            continue
        m = re.match(r"^\*Figure ([^*]+)\.\*\s*(.*)", p, re.S)
        if m:
            legends.append(f"**Figure {m.group(1).strip()}.** {m.group(2).strip()}")
            continue
        keep.append(p)
    return join(keep).strip(), legends


REFS_NOTE = ("<!-- refs: numbered from the [@key] citations in the text and literature/library.json when "
             "the page shows or exports the paper; do not number by hand -->")


def _cite_sources(project, md: str) -> str:
    """Seed the library (intake papers, the method cards the Methods name) and turn their
    '(Author, year; doi:…)' mentions into [@key]. Offline it keeps the text and the entries unchecked."""
    from . import refs
    try:
        refs.import_papers_json(project)
        cards = set(re.findall(r"`([a-z0-9_]+)`", md))
        refs.import_cards(project, cards)
    except Exception:  # noqa: BLE001  the draft must not fail on a library problem
        return md
    return refs.normalize(md, refs.library(project))[0]


def draft(project, title: str | None = None, force: bool = False) -> Path:
    """Version 1 from report/report.md (drafted first if missing)."""
    project = Path(project)
    if exists(project) and not force:
        raise FileExistsError(f"{folder(project)} already has a paper; revise it with `paper save`")
    rep = project / "report" / "report.md"
    if not rep.exists():
        from .draft import draft_report
        rep = draft_report(project)
    t0, secs = _sections(rep.read_text(encoding="utf-8"))
    results, legends = _legends(_pick(secs, "results"))
    figs = [p for p in paragraphs(_pick(secs, "results")) if p.startswith("![")]
    agent = lambda s: f"<!-- AGENT: {s} -->"  # noqa: E731
    L = [f"# {title or t0 or project.name}", "",
         agent("Authors and affiliations."), "",
         "## Abstract", "",
         agent("Structured, ≤250 words: Background, Methods, Results with the key numbers from Results, "
               "Conclusions. No claim that is not in Results."), "",
         "## Introduction", "",
         _pick(secs, "background") or agent("Background. Cite with [@key] from literature/library.json; add a paper "
                                             "by `python -m bioflow refs add <project> <PMID|DOI>`."), "",
         agent("Last paragraph: the gap and the question this study answers, in one or two sentences."), "",
         "## Results", "",
         results or agent("One subsection per finding: claim, figure panel, statistic, n biological replicates."), "",
         *[f for f in figs], "" if figs else "",
         "## Discussion", "",
         agent("Main finding in one paragraph; compare with published work ([@key] citations from the library); "
               "mechanism as hypothesis, not fact."), ""]
    targets = _pick(secs, "key findings")
    if targets:
        L += ["### Candidate targets", "", targets, ""]
    lim = _pick(secs, "limitations")
    L += ["### Limitations", "", lim or agent("Specific limitations."), "",
          "## Methods", "", _pick(secs, "methods"), "",
          "## Data availability", "", _pick(secs, "data"), "",
          "## Figure legends", "", *(sum(([x, ""] for x in legends), []) or [agent("Figure legends.")]), "",
          "## References", "", REFS_NOTE, "",
          *[l for l in _pick(secs, "references").splitlines() if l.strip() and "<!--" not in l], ""]
    md = _split_lines("\n".join(L))
    md = _cite_sources(project, md)
    md = md.replace("](../results/", "](../../results/")  # versions/ sits one level deeper than report/
    folder(project).joinpath("versions").mkdir(parents=True, exist_ok=True)
    version_path(project, 1).write_text(md, encoding="utf-8")
    _write_meta(project, {"title": title or t0 or project.name, "current": 1, "source": str(rep.relative_to(project)),
                          "versions": [{"v": 1, "at": _now(), "by": "bioflow", "note": "first draft from the report",
                                        "addressed": []}], "request": None})
    if not (folder(project) / "comments.json").exists():
        _write_comments(project, [])
    return version_path(project, 1)


# ---------------------------------------------------------------- comments
def add_comment(project, para: int, text_: str, quote: str = "", by: str = "user") -> dict:
    m = meta(project)
    paras = paragraphs(text(project))
    if not 0 <= int(para) < len(paras):
        raise ValueError(f"paragraph {para} not in version {m['current']}")
    if quote and quote not in paras[int(para)]:
        raise ValueError("the quoted text is not in that paragraph")
    items = comments(project)
    n = max((int(c["id"][1:]) for c in items), default=0) + 1
    c = {"id": f"c{n}", "v": m["current"], "para": int(para), "quote": quote.strip(), "text": text_.strip(),
         "at": _now(), "by": by, "status": "open", "reply": ""}
    items.append(c)
    _write_comments(project, items)
    return c


def set_comment(project, cid: str, status: str | None = None, reply: str | None = None,
                by: str = "user", text_: str | None = None) -> dict:
    items = comments(project)
    c = next((x for x in items if x["id"] == cid), None)
    if c is None:
        raise KeyError(cid)
    if status is not None:
        if status not in STATUS:
            raise ValueError(f"status must be one of {STATUS}")
        c["status"] = status
        if status == "open":
            c.pop("resolved_in", None)
        else:
            c.setdefault("resolved_in", meta(project)["current"])
            c["resolved_at"], c["resolved_by"] = _now(), by
    if reply is not None:
        c["reply"] = reply
    if text_ is not None:
        c["text"] = text_
    _write_comments(project, items)
    return c


def open_comments(project) -> list[dict]:
    return [c for c in comments(project) if c["status"] == "open"]


def comments_text(project, all_: bool = False) -> str:
    """What an agent needs to revise: each comment, the paragraph it sits on now, the quote."""
    m = meta(project)
    paras = paragraphs(text(project))
    rows = comments(project) if all_ else open_comments(project)
    out = [f"{title(paras, m)} · current v{m['current']:03d} ({version_path(project).relative_to(project)}) · "
           f"{len(open_comments(project))} open comment(s)"]
    if m.get("request"):
        out.append(f"Revision requested by the user at {m['request']['at']}.")
    for c in rows:
        i = anchor(c, paras, m["current"])
        out += ["", f"[{c['id']}] {c['status']} · made on v{c['v']:03d} · {c['at'][:16]} · by {c['by']}",
                f"  comment: {c['text']}"]
        if c.get("quote"):
            out.append(f"  on text: “{c['quote']}”")
        out.append(f"  paragraph {i}: {paras[i][:600]}" if i is not None else
                   "  paragraph: not found in the current version (the text it pointed at was changed)")
        if c.get("reply"):
            out.append(f"  reply: {c['reply']}")
    return "\n".join(out)


# ---------------------------------------------------------------- versions
def save_version(project, md: str, by: str = "agent", note: str = "", done=(), wontfix=(),
                 replies: dict | None = None) -> dict:
    """A new version; comments in `done` / `wontfix` are closed by it, `replies` answer them."""
    m = meta(project)
    md = md if md.endswith("\n") else md + "\n"
    if md == text(project):
        raise ValueError("no change from the current version")
    ids = {c["id"] for c in comments(project)}
    for cid in [*done, *wontfix, *(replies or {})]:
        if cid not in ids:
            raise KeyError(f"no comment {cid}")
    v = m["current"] + 1
    version_path(project, v).write_text(md, encoding="utf-8")
    m["current"] = v
    m["versions"].append({"v": v, "at": _now(), "by": by, "note": note, "addressed": list(done) + list(wontfix)})
    if by != "user" and m.get("request"):
        m["request"] = None  # the agent answered the request
    _write_meta(project, m)
    for cid in done:
        set_comment(project, cid, "done", by=by)
    for cid in wontfix:
        set_comment(project, cid, "wontfix", by=by)
    for cid, r in (replies or {}).items():
        set_comment(project, cid, reply=r, by=by)
    return m["versions"][-1]


def edit_paragraph(project, para: int, expect: str, new: str, by: str = "user") -> dict:
    """The user rewrites one paragraph in the page: a new version (stale edits refused)."""
    paras = paragraphs(text(project))
    if not 0 <= int(para) < len(paras) or paras[int(para)] != expect:
        raise ValueError("the paragraph changed since the page loaded; reload")
    new_paras = paragraphs(new) if new.strip() else []
    paras[int(para):int(para) + 1] = new_paras
    return save_version(project, join(paras), by=by, note=f"edited paragraph {para} in the notebook")


def request_revision(project) -> dict:
    m = meta(project)
    m["request"] = {"at": _now(), "comments": [c["id"] for c in open_comments(project)]}
    _write_meta(project, m)
    return m["request"]


def diff(project, a: int | None = None, b: int | None = None) -> list[str]:
    m = meta(project)
    b = b or m["current"]
    a = a or max(1, b - 1)
    return list(difflib.unified_diff(text(project, a).splitlines(), text(project, b).splitlines(),
                                     f"v{a:03d}", f"v{b:03d}", lineterm="", n=1))


def word_diff(old: str, new: str) -> list[tuple[str, str]]:
    """(op, text) runs for the page: '=' same, '-' removed, '+' added. Splits on words and CJK chars."""
    tok = lambda s: re.findall(r"[㐀-鿿]|\w+|\s+|[^\w\s]", s)  # noqa: E731
    a, b = tok(old), tok(new)
    out = []
    for op, i1, i2, j1, j2 in difflib.SequenceMatcher(None, a, b, autojunk=False).get_opcodes():
        if op == "equal":
            out.append(("=", "".join(a[i1:i2])))
        else:
            if i2 > i1:
                out.append(("-", "".join(a[i1:i2])))
            if j2 > j1:
                out.append(("+", "".join(b[j1:j2])))
    return out


def para_diff(project, a: int, b: int) -> list[dict]:
    """Paragraph-aligned diff of two versions for the page."""
    pa, pb = paragraphs(text(project, a)), paragraphs(text(project, b))
    out = []
    for op, i1, i2, j1, j2 in difflib.SequenceMatcher(None, pa, pb, autojunk=False).get_opcodes():
        if op == "equal":
            out += [{"op": "=", "text": p} for p in pa[i1:i2]]
        elif op == "replace" and i2 - i1 == j2 - j1:
            out += [{"op": "~", "runs": word_diff(x, y)} for x, y in zip(pa[i1:i2], pb[j1:j2])]
        else:
            out += [{"op": "-", "text": p} for p in pa[i1:i2]] + [{"op": "+", "text": p} for p in pb[j1:j2]]
    return out


# ---------------------------------------------------------------- checks + export
def check(project) -> dict:
    from . import report
    f = version_path(project)
    out = {k: v for k, v in report.check_all(project, f).items()}
    body = f.read_text(encoding="utf-8")
    out["agent_items"] = re.findall(r"<!-- AGENT: (.*?) -->", body)
    out["unverified"] = [l.strip() for l in body.splitlines() if "UNVERIFIED" in l]
    out["open_comments"] = [f"{c['id']}: {c['text']}" for c in open_comments(project)]
    from . import refs
    for k, v in refs.check(project, body).items():
        out[f"cite_{k}"] = v
    return out


def cite(project, para: int | None, ids, after: str = "", by: str = "agent", expect: str | None = None) -> dict:
    """Insert citations into paragraph `para` of the current version as a new version. `ids` are
    library keys, PMIDs or DOIs; ids the library lacks are fetched (and so verified) first."""
    from . import refs
    lib = refs.by_key(project)
    keys, fetch = [], []
    for i in ids:
        i = str(i).strip().lstrip("@")
        if i in lib:
            keys.append(i)
        elif i:
            fetch.append(i)
    if fetch:
        keys += [e["key"] for e in refs.add(project, fetch, found_by=f"paper cite ({by})", by=by)]
    if not keys:
        raise ValueError("nothing to cite")
    md = text(project)
    if para is None:  # find the one paragraph holding `after`
        hits = [i for i, x in enumerate(paragraphs(md)) if after and after in x]
        if len(hits) != 1:
            raise ValueError(f"{len(hits)} paragraphs contain “{after[:60]}”; give --para or quote more words")
        para = hits[0]
    if expect is not None and paragraphs(md)[int(para)] != expect:
        raise ValueError("the paragraph changed since the page loaded; reload")
    new = refs.insert(md, int(para), keys, after)
    return save_version(project, new, by=by, note="cited " + ", ".join(f"@{k}" for k in keys)
                        + f" in paragraph {int(para) + 1}")


def export(project, to: str = "docx", style: str = "vancouver") -> Path:
    from .draft import export as _export
    return _export(project, to, report=version_path(project), style=style)


def title(paras: list[str], m: dict) -> str:
    """The version's own first heading (a revision may retitle the paper)."""
    first = next((p for p in paras if p.startswith("# ")), "")
    return first[2:].strip() or m.get("title", "")


def summary(project) -> dict | None:
    """For the notebook's topic page."""
    if not exists(project):
        return None
    m, C = meta(project), comments(project)
    last = m["versions"][-1]
    return {"title": title(paragraphs(text(project)), m), "current": m["current"], "n_versions": len(m["versions"]),
            "last": last, "request": m.get("request"),
            "open": sum(c["status"] == "open" for c in C), "closed": sum(c["status"] != "open" for c in C)}


def state(project, v: int | None = None, compare: int | None = None) -> dict:
    """Everything the paper page shows."""
    m = meta(project)
    v = int(v or m["current"])
    paras = paragraphs(text(project, v))
    C = []
    for c in comments(project):
        i = anchor(c, paras, v)
        C.append(dict(c, anchor=i))
    from . import refs
    out = {"meta": m, "v": v, "paragraphs": paras, "comments": C, "title": title(paras, m),
           "agent_items": len(re.findall(r"<!-- AGENT:", "\n".join(paras))),
           "refs": refs.summary(project, join(paras))}
    if compare:
        out["compare"] = int(compare)
        out["diff"] = para_diff(project, int(compare), v)
    return out
