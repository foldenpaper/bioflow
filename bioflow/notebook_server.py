"""Local web view of the project notebook: python -m bioflow notebook [--port 8765].

Standard library only. Reads <base>/<project>/{datasets.yaml,progress.md,todo.md} on every
request, so edits by any agent, by hand, or by results synced back from Colab appear in the
open page within a few seconds (it polls /api/version). Binds to 127.0.0.1 only.
"""
from __future__ import annotations

import errno
import json
import mimetypes
import re
import sys
import threading
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import unquote, urlparse

from . import edits, notebook as nb
from .project import ROOT, default_base

PAGE = Path(__file__).resolve().parent / "templates" / "notebook.html"


def _style() -> dict:
    s = json.loads((ROOT / "style.json").read_text(encoding="utf-8"))
    return {"palettes": s.get("palettes", {})}


def _state(base: Path) -> dict:
    snap = nb.snapshot(base)
    shown = str(base.resolve())
    if "/CloudStorage/GoogleDrive-" in shown and "/" in shown.split("/CloudStorage/GoogleDrive-", 1)[1]:
        shown = "MyDrive/" + shown.split("/CloudStorage/GoogleDrive-", 1)[1].split("/", 2)[2]
    snap["base"] = shown.replace(str(Path.home()), "~")
    snap["style"] = _style()
    snap["steps"] = nb.STEPS
    snap["step_status"] = nb.STEP_STATUS
    snap["dataset_status"] = nb.DATASET_STATUS
    return snap


def _stale() -> str:
    """The code on disk is newer than the running server (e.g. after `git pull`): the page is
    re-read from disk on every request but the Python modules are not, so new pages break."""
    from . import __version__
    import re
    m = re.search(r'__version__\s*=\s*"([^"]+)"', (ROOT / "bioflow" / "__init__.py").read_text(encoding="utf-8"))
    return m.group(1) if m and m.group(1) != __version__ else ""


def export_html(base, out) -> Path:
    """A single self-contained, read-only HTML snapshot (open it anywhere, e.g. on a phone)."""
    data = json.dumps(_state(Path(base)), ensure_ascii=False).replace("</", "<\\/")
    html = PAGE.read_text(encoding="utf-8").replace(
        "<!--STATIC-->", f"<script>window.__STATIC__ = {data};</script>")
    out = Path(out)
    out.write_text(html, encoding="utf-8")
    return out


def _todo_text(proj, line: int) -> str:
    f = Path(proj) / "todo.md"
    lines = f.read_text(encoding="utf-8").splitlines() if f.exists() else []
    return lines[line].strip() if 0 <= line < len(lines) else ""


def _step_status(proj, dataset: str, step: str) -> str:
    rows = nb.read_progress(proj)["datasets"].get(dataset, [])
    return next((r["status"] for r in rows if r["step"][:2] == str(step)[:2]), "")


def make_handler(base: Path):
    class H(BaseHTTPRequestHandler):
        def log_message(self, *a):  # quiet
            pass

        def _send(self, code, body, ctype="application/json; charset=utf-8"):
            if isinstance(body, (dict, list)):
                body = json.dumps(body, ensure_ascii=False).encode("utf-8")
            elif isinstance(body, str):
                body = body.encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", ctype)
            self.send_header("Cache-Control", "no-store")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def _project(self, name) -> Path:
            """A topic by id: '<program>' (main topic) or '<program>/<slug>' (sub-topic)."""
            from .project import resolve_topic
            p = resolve_topic(base, name)
            if p.parent.name == "topics":
                if p in nb.program_topics(p.parent.parent):
                    return p
            elif p in nb.list_projects(base):
                return p
            raise KeyError(name)

        def do_GET(self):
            path = unquote(urlparse(self.path).path)
            try:
                if path in ("/", "/index.html"):
                    return self._send(200, PAGE.read_text(encoding="utf-8"), "text/html; charset=utf-8")
                if path == "/api/state":
                    return self._send(200, _state(base))
                if path == "/api/colab":
                    from . import colab_monitor
                    return self._send(200, colab_monitor.status(base))
                if path == "/api/kb":
                    from . import knowledge
                    return self._send(200, knowledge.index(base))
                if path == "/api/learn":
                    from . import learn
                    return self._send(200, learn.inbox())
                if path == "/api/method":
                    from urllib.parse import parse_qs
                    from . import knowledge
                    q = {k: v[0] for k, v in parse_qs(urlparse(self.path).query).items()}
                    return self._send(200, knowledge.method(base, q["id"]))
                if path == "/api/memory/search":
                    from urllib.parse import parse_qs
                    from . import memory
                    q = {k: v[0] for k, v in parse_qs(urlparse(self.path).query).items()}
                    try:
                        limit = max(1, min(100, int(q.get("limit") or 12)))
                    except (TypeError, ValueError):
                        return self._send(400, {"error": "limit must be an integer"})
                    hits = memory.search(
                        q.get("q", ""),
                        kind=q.get("kind") or None,
                        project=q.get("project") or None,
                        limit=limit,
                        base=base,
                        log_lesson_hits=False,
                    )
                    return self._send(200, {"hits": hits, "status": memory.status()})
                if path == "/api/memory/card":
                    from urllib.parse import parse_qs
                    from . import memory
                    q = {k: v[0] for k, v in parse_qs(urlparse(self.path).query).items()}
                    cid = (q.get("id") or "").strip()
                    if not cid:
                        return self._send(400, {"error": "id is required"})
                    return self._send(200, memory.card_profile(cid, base=base))
                if path == "/api/memory/lessons":
                    from urllib.parse import parse_qs
                    from . import memory
                    q = {k: v[0] for k, v in parse_qs(urlparse(self.path).query).items()}
                    try:
                        days = int(q.get("days") or 90)
                    except (TypeError, ValueError):
                        return self._send(400, {"error": "days must be a positive integer"})
                    if days < 1:
                        return self._send(400, {"error": "days must be >= 1"})
                    days = min(3650, days)
                    return self._send(200, {"lessons": memory.lesson_usage(base=base, stale_days=days),
                                            "stale_days": days})
                if path == "/api/step":
                    from urllib.parse import parse_qs
                    q = {k: v[0] for k, v in parse_qs(urlparse(self.path).query).items()}
                    return self._send(200, nb.step_detail(self._project(q["project"]), q["dataset"], q["step"]))
                if path in ("/api/run", "/api/trace"):
                    from urllib.parse import parse_qs
                    from . import provenance as pv
                    q = {k: v[0] for k, v in parse_qs(urlparse(self.path).query).items()}
                    proj = self._project(q["project"])
                    if path == "/api/trace":
                        return self._send(200, pv.trace(proj, q["file"]))
                    return self._send(200, pv.run_page(proj, q["id"]))
                if path == "/api/paper":
                    from urllib.parse import parse_qs
                    from . import paper
                    q = {k: v[0] for k, v in parse_qs(urlparse(self.path).query).items()}
                    proj = self._project(q["project"])
                    if not paper.exists(proj):
                        return self._send(200, {"exists": False, "has_report": (proj / "report" / "report.md").exists()})
                    return self._send(200, dict(paper.state(proj, q.get("v") or None, q.get("compare") or None),
                                                exists=True))
                if path == "/api/version":
                    return self._send(200, {"version": nb.snapshot(base)["version"], "stale": _stale()})
                if path.startswith("/fig/"):
                    name, fname = path[len("/fig/"):].rsplit("/", 1)  # topic ids may hold a '/'
                    p = self._project(name) / "results" / "figures" / Path(fname).name
                    if p.suffix.lower() != ".png" or not p.exists():
                        return self._send(404, {"error": "not found"})
                    return self._send(200, p.read_bytes(), mimetypes.guess_type(p.name)[0])
                return self._send(404, {"error": "not found"})
            except (KeyError, ValueError):
                return self._send(404, {"error": "not found"})

        def _paper(self, proj, path, req) -> dict:
            from . import paper
            act = path[len("/api/paper/"):]
            if act == "draft":
                paper.draft(proj, title=req.get("title") or None)
                edits.record(proj, "论文", "", "v001 由报告起草", "起草", "paper/versions/v001.md", by="user")
            elif act == "comment":
                c = paper.add_comment(proj, int(req["para"]), str(req["text"]), str(req.get("quote", "")))
                edits.record(proj, "论文批注", "", (f"“{c['quote']}” → " if c["quote"] else "") + c["text"], "新增",
                             f"paper v{c['v']:03d} 第 {c['para'] + 1} 段 · {c['id']}")
            elif act == "comment/status":
                before = next(c for c in paper.comments(proj) if c["id"] == req["id"])
                c = paper.set_comment(proj, str(req["id"]), status=req.get("status"), text_=req.get("text"))
                edits.record(proj, "论文批注", f"{before['status']} · {before['text']}", f"{c['status']} · {c['text']}",
                             where=f"paper/comments.json {c['id']}")
            elif act == "request":
                r = paper.request_revision(proj)
                edits.record(proj, "论文", "", f"请 AI 按 {len(r['comments'])} 条批注修改", "请求修改",
                             f"paper v{paper.meta(proj)['current']:03d}")
            elif act == "para":
                i = int(req["para"])
                v = paper.edit_paragraph(proj, i, str(req["expect"]), str(req["text"]))
                edits.record(proj, "论文正文", str(req["expect"]), str(req["text"]),
                             where=f"paper v{v['v'] - 1:03d} → v{v['v']:03d} 第 {i + 1} 段")
            elif act == "cite":
                i = int(req["para"])
                ids = [x for x in re.split(r"[\s,;]+", str(req.get("ids", ""))) if x]
                v = paper.cite(proj, i, ids, str(req.get("after", "")), by="user", expect=str(req["expect"]))
                edits.record(proj, "论文引用", "", v["note"], "插入引用",
                             f"paper v{v['v'] - 1:03d} → v{v['v']:03d} 第 {i + 1} 段")
            elif act == "verify":
                from . import refs
                keys = refs.order(paper.text(proj))
                refs.verify(proj, keys, only_unchecked=True)
            else:
                raise KeyError(act)
            return dict(paper.state(proj), exists=True, ok=True)

        def do_POST(self):
            path = urlparse(self.path).path
            try:
                n = int(self.headers.get("Content-Length", 0))
                req = json.loads(self.rfile.read(n) or b"{}")
                if path.startswith("/api/colab/"):
                    from . import colab_monitor
                    if path == "/api/colab/stop":
                        name = str(req["name"])
                        if name not in {x["name"] for x in colab_monitor.status(base)["sessions"]}:
                            return self._send(404, {"error": "no such session"})
                        out = colab_monitor.stop(name)
                        colab_monitor.finish(base, name)
                    elif path == "/api/colab/release":
                        out = "\n".join(colab_monitor.orphans(release=True))
                    else:
                        return self._send(404, {"error": "not found"})
                    return self._send(200, {"ok": True, "output": out[-500:],
                                            "colab": colab_monitor.status(base, 0)})
                if path == "/api/learn":
                    from . import knowledge, learn, memory
                    kind, iid = str(req["kind"]), str(req["id"])
                    if req["action"] == "accept":
                        out = learn.accept(kind, iid, note=str(req.get("note", "")))
                    elif req["action"] == "reject":
                        out = learn.reject(kind, iid, str(req.get("reason", "")))
                    else:
                        return self._send(400, {"error": "action must be accept or reject"})
                    if memory.default_db_path().exists():
                        try:
                            memory.build_index(base=base)
                        except Exception:  # noqa: BLE001
                            pass
                    return self._send(200, {"ok": True, "written": out, "inbox": learn.inbox(),
                                            "kb": knowledge.index(base)})
                if path == "/api/memory/index":
                    from . import memory
                    info = memory.build_index(base=base)
                    return self._send(200, {"ok": True, **info})
                if path == "/api/memory/prune":
                    from . import learn, memory
                    try:
                        days = int(req.get("days") or 90)
                    except (TypeError, ValueError):
                        return self._send(400, {"error": "days must be a positive integer"})
                    if days < 1:
                        return self._send(400, {"error": "days must be >= 1"})
                    days = min(3650, days)
                    proposed = memory.propose_prune_lessons(base=base, stale_days=days)
                    return self._send(200, {"ok": True, "proposed": len(proposed), "inbox": learn.inbox()})
                if path == "/api/topic":
                    from .project import new_topic
                    prog = self._project(req["program"])
                    t = new_topic(prog, str(req["question"]).strip(), slug=req.get("slug") or None,
                                  datasets=req.get("datasets") or None, derived_from=req.get("from") or None,
                                  result=req.get("result") or None, note=str(req.get("note", "")))
                    from .project import topic_id
                    edits.record(t, "小课题", "", str(req["question"]).strip(), "新建",
                                 where=f"topics/{t.name}", note=str(req.get("note", "")))
                    return self._send(200, {"ok": True, "id": topic_id(t), "state": _state(base)})
                proj = self._project(req["project"])
                if path.startswith("/api/paper/"):
                    return self._send(200, self._paper(proj, path, req))
                if path == "/api/todo":
                    act = req["action"]
                    if act == "add":
                        nb.add_todo(proj, req["text"], req.get("due", ""), bool(req.get("important")))
                        edits.record(proj, "待办", "", nb._todo_line(req["text"], False, req.get("due", ""),
                                                                  bool(req.get("important"))), "新增", "todo.md")
                        ok = True
                    else:
                        before = _todo_text(proj, int(req["line"]))
                        ok = nb.edit_todo(proj, int(req["line"]), req["expect"],
                                          done=req.get("done"), delete=act == "delete",
                                          text=req.get("text"), due=req.get("due"),
                                          important=req.get("important"))
                        if ok:
                            after = "" if act == "delete" else _todo_text(proj, int(req["line"]))
                            edits.record(proj, "待办", before, after, "删除" if act == "delete" else "修改",
                                         f"todo.md 第 {int(req['line']) + 1} 行")
                elif path == "/api/step":
                    before = _step_status(proj, req["dataset"], req["step"])
                    nb.set_step(proj, req["dataset"], req["step"], req["status"])
                    edits.record(proj, "步骤状态", before, req["status"],
                                 where=f"progress.md {req['dataset']} · {req['step']}")
                    ok = True
                elif path == "/api/decision":
                    from . import decisions
                    d = decisions.find(proj, req["key"]) or {}
                    if req.get("seen"):
                        decisions.mark_seen(proj, [req["key"]])
                        edits.record(proj, "决策", "", d.get("title", req["key"]), "知道了",
                                     f"decisions.yaml {req['key']}")
                    else:
                        decisions.resolve(proj, req["key"], str(req["chosen"]), by="user")
                        edits.record(proj, "决策", d.get("chosen") or "（未定）", str(req["chosen"]),
                                     where=f"decisions.yaml {req['key']}", note=d.get("title", ""))
                    ok = True
                elif path == "/api/plan/step":
                    from . import plan as pl
                    d = next(x for x in pl.load(proj)["datasets"] if x["id"] == req["dataset"])
                    before = next((st.get("card") for st in d.get("steps", []) if st["step"] == req["step"]), None)
                    pl.set_step_card(proj, req["dataset"], req["step"], req.get("card") or None)
                    edits.record(proj, "方案方法", before or "skip", req.get("card") or "skip",
                                 where=f"plan.yaml {req['dataset']} · {req['step']}")
                    ok = True
                elif path == "/api/plan/approve":
                    from . import decisions, plan as pl
                    import yaml
                    bad = [b for b in pl.check(pl.load(proj), proj) if "approved" not in b]
                    if bad:
                        return self._send(409, {"ok": False, "error": "；".join(bad)})
                    raw = pl.load(proj)
                    edits.record(proj, "方案", raw.get("status") or "draft", "approved", "确认方案", "plan.yaml status")
                    raw["status"] = "approved"
                    pl.plan_path(proj).write_text(yaml.safe_dump(raw, sort_keys=False, allow_unicode=True,
                                                                 width=100), encoding="utf-8")
                    decisions.record(proj, "plan:approved", "auto", "Plan approved", "approved in the notebook",
                                     step="plan", chosen="approved")
                    decisions.resolve(proj, "plan:approved", "approved", by="user")
                    ok = True
                elif path == "/api/dataset":
                    allowed = {"status", "role", "notes"}
                    cur = next((d for d in nb.read_datasets(proj) if str(d.get("id")) == str(req["id"])), {})
                    new = {k: v for k, v in req.items() if k in allowed}
                    nb.upsert_dataset(proj, req["id"], **new)
                    for k, v in new.items():
                        edits.record(proj, "数据集", cur.get(k, ""), v, where=f"datasets.yaml {req['id']} · {k}")
                    ok = True
                else:
                    return self._send(404, {"error": "not found"})
                return self._send(200 if ok else 409, {"ok": ok, "state": _state(base)})
            except (KeyError, ValueError, FileNotFoundError, FileExistsError, json.JSONDecodeError) as e:
                return self._send(400, {"error": str(e)})
            except Exception as e:  # noqa: BLE001  (colab CLI failures)
                return self._send(502, {"error": str(e)[-300:]})

    return H


def serve(base=None, port: int = 8765, open_browser: bool = True) -> None:
    base = Path(base) if base else default_base()
    try:
        srv = ThreadingHTTPServer(("127.0.0.1", port), make_handler(base))
    except OSError as e:
        if e.errno in (errno.EADDRINUSE, 48, 98, 10048):  # address in use (macOS, Linux, Windows)
            kill_hint = (
                f"Get-NetTCPConnection -LocalPort {port} -State Listen | "
                f"ForEach-Object {{ Stop-Process -Id $_.OwningProcess -Force }}"
                if sys.platform == "win32"
                else f"lsof -ti tcp:{port} | xargs kill"
            )
            raise SystemExit(f"端口 {port} 已被占用：多半是旧的笔记本服务还开着。\n"
                             f"关掉它：{kill_hint}  然后重新打开；"
                             f"或者换个端口：python -m bioflow notebook --port {port + 1}")
        raise
    url = f"http://127.0.0.1:{port}/"
    print(f"BioFlow 项目笔记本: {url}  (课题目录 {base}; Ctrl+C 退出)")
    if open_browser:
        threading.Timer(0.6, lambda: webbrowser.open(url)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
