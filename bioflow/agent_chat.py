"""Chat with the Antigravity CLI (agy) from the project notebook, one conversation per topic.

The notebook page posts a message; this module runs
``agy -p <prompt> --output-format stream-json [--conversation <id>]`` in the BioFlow repository
(so agy reads AGENTS.md and the user's BioFlow plugin) and turns agy's NDJSON lines into a few
small events for the page: ``text`` (the reply so far), ``tool`` (a tool call and its result),
``notice`` (agy's stderr, e.g. a step that needs approval) and ``done``.

Approvals are never bypassed: no ``--dangerously-skip-permissions``. In headless mode agy
soft-denies a tool that needs approval (it says so on stderr); the page shows that and tells the
user to continue the same conversation in the Antigravity app or ``agy`` where they can approve.

agy signs in with the user's Google account (no API key): the key variables are removed from
its environment, as in my-harness/harness.py. History lives in ``<topic>/agent/chat.jsonl``.
"""
from __future__ import annotations

import json
import os
import queue
import re
import shutil
import subprocess
import threading
import time
from pathlib import Path
from typing import Iterator

from .project import ROOT, read_meta

CHAT_DIR = "agent"
CHAT_FILE = "chat.jsonl"
MAX_MESSAGE = 8000
_RUNNING: dict[str, subprocess.Popen] = {}
_LOCK = threading.Lock()

AUTH_RE = re.compile(r"authenticat|not logged in|log ?in required|sign ?in|credential|oauth|keyring", re.I)
APPROVAL_RE = re.compile(r"approv|permission|soft-den|denied|not allowed|requires? (?:your )?confirmation", re.I)


def find_agy() -> str | None:
    """$BIOFLOW_AGY, then PATH, then the usual install folders (a notebook started from Finder
    or a .command file may not have the shell's PATH)."""
    env = os.environ.get("BIOFLOW_AGY")
    if env:
        return env if Path(env).exists() or shutil.which(env) else None
    hit = shutil.which("agy")
    if hit:
        return hit
    for d in ("~/.local/bin", "~/.antigravity/bin", "~/bin", "/opt/homebrew/bin", "/usr/local/bin"):
        p = Path(d).expanduser() / "agy"
        if p.exists() and os.access(p, os.X_OK):
            return str(p)
    return None


def status() -> dict:
    agy = find_agy()
    out = {"installed": bool(agy), "path": agy, "version": "", "cwd": _display(ROOT)}
    if not agy:
        out["hint"] = ("没找到 Antigravity CLI（agy）。在终端安装并登录一次："
                       "curl -fsSL https://antigravity.google/cli/install.sh | bash，然后运行 agy 用 Google 账号登录。"
                       "装在别处时可设 BIOFLOW_AGY=路径 再开笔记本。")
        return out
    try:
        r = subprocess.run([agy, "--version"], capture_output=True, text=True, timeout=8)
        out["version"] = (r.stdout or r.stderr).strip().splitlines()[0][:80] if (r.stdout or r.stderr).strip() else ""
    except Exception:  # noqa: BLE001  (a broken binary still gets the chance to explain itself on run)
        pass
    return out


def _display(p: Path) -> str:
    return str(p).replace(str(Path.home()), "~")


def chat_path(topic_dir: Path) -> Path:
    return Path(topic_dir) / CHAT_DIR / CHAT_FILE


def history(topic_dir: Path, limit: int = 200) -> list[dict]:
    f = chat_path(topic_dir)
    if not f.exists():
        return []
    rows = []
    for line in f.read_text(encoding="utf-8").splitlines():
        try:
            rows.append(json.loads(line))
        except json.JSONDecodeError:
            continue
    return rows[-limit:]


def _append(topic_dir: Path, row: dict) -> None:
    f = chat_path(topic_dir)
    f.parent.mkdir(parents=True, exist_ok=True)
    with f.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(row, ensure_ascii=False) + "\n")


def last_conversation(topic_dir: Path) -> str | None:
    """The conversation to continue: the newest one, unless the user started a new one after it."""
    for row in reversed(history(topic_dir)):
        if row.get("role") == "new":
            return None
        if row.get("conversation_id"):
            return row["conversation_id"]
    return None


def new_conversation(topic_dir: Path) -> None:
    _append(topic_dir, {"role": "new", "time": _now()})


def _now() -> str:
    return time.strftime("%Y-%m-%d %H:%M:%S")


def build_prompt(base: Path, tid: str, topic_dir: Path, message: str, first: bool) -> str:
    meta = read_meta(topic_dir)
    if not first:
        return f"[BioFlow 笔记本 · 当前课题 {tid}]\n{message}"
    lines = [
        "[BioFlow 笔记本 · 这条消息来自项目笔记本网页里的对话框]",
        f"当前课题 id：{tid}（用 bioflow 命令时就写这个 id）",
        f"课题问题：{meta.get('topic', tid)}",
        f"课题文件夹：{_display(topic_dir)}",
        f"项目目录 BIOFLOW_PROJECTS：{_display(base)}",
        "按仓库 AGENTS.md 开工（先读 LESSONS.md，再用 BioFlow 工具看 status / edits / decisions）。"
        "用中文回答，先给结论。写入类操作按插件的批准机制来，不要绕过；需要批准时说清楚要批准什么。",
        "---",
        message,
    ]
    return "\n".join(lines)


def engine_env(base: Path) -> dict:
    env = dict(os.environ)
    env.pop("GEMINI_API_KEY", None)  # sign in with the Google account, not an API key
    env.pop("GOOGLE_API_KEY", None)
    env["BIOFLOW_PROJECTS"] = str(base)  # the agent sees the projects this notebook shows
    venv_bin = ROOT / ".venv" / "bin"
    if venv_bin.is_dir():
        env["PATH"] = str(venv_bin) + os.pathsep + env.get("PATH", "")
    return env


def command(agy: str, prompt: str, conversation: str | None) -> list[str]:
    cmd = [agy, "-p", prompt, "--output-format", "stream-json",
           "--print-timeout", os.environ.get("BIOFLOW_AGY_TIMEOUT", "30m")]
    if conversation:
        cmd += ["--conversation", conversation]
    model = os.environ.get("BIOFLOW_AGY_MODEL")
    if model:
        cmd += ["--model", model]
    return cmd


def is_running(tid: str) -> bool:
    with _LOCK:
        p = _RUNNING.get(tid)
        return bool(p and p.poll() is None)


def stop(tid: str) -> bool:
    with _LOCK:
        p = _RUNNING.get(tid)
    if not p or p.poll() is not None:
        return False
    p.terminate()
    try:
        p.wait(timeout=5)
    except subprocess.TimeoutExpired:
        p.kill()
    return True


class _Text:
    """agy sends a reply as ACTIVE deltas then a DONE step whose text_delta may be the last piece or
    the whole text. Keep the full text per step and accept either form."""

    def __init__(self):
        self.steps: dict = {}

    def add(self, step, delta: str) -> str:
        cur = self.steps.get(step, "")
        cur = delta if delta.startswith(cur) else cur + delta
        self.steps[step] = cur
        return cur

    def full(self) -> str:
        return "\n\n".join(t for t in self.steps.values() if t)


def _tool_event(su: dict) -> dict:
    info = su.get("tool_info") or {}
    out = info.get("output")
    if out is not None and not isinstance(out, str):
        out = json.dumps(out, ensure_ascii=False)
    err = info.get("error")
    if isinstance(err, dict):
        err = err.get("message") or err.get("type") or json.dumps(err, ensure_ascii=False)
    params = info.get("parameters") or {}
    return {"type": "tool", "step": su.get("step_index"), "state": su.get("state"),
            "name": info.get("name") or su.get("tool_name") or "tool",
            "params": params if isinstance(params, dict) else {"value": params},
            "output": (out or "")[:4000], "error": err or "",
            "subagent": bool(su.get("subagent_info"))}


def _hint(text: str) -> str:
    if AUTH_RE.search(text or ""):
        return "Antigravity 还没登录或登录过期：在终端运行一次 agy，用 Google 账号登录，再回来重试。"
    return ""


def chat(base: Path, tid: str, topic_dir: Path, message: str, *, new: bool = False) -> Iterator[dict]:
    """Run one turn and yield events for the page. Records the turn in <topic>/agent/chat.jsonl."""
    message = (message or "").strip()
    if not message:
        raise ValueError("消息是空的")
    if len(message) > MAX_MESSAGE:
        raise ValueError(f"消息太长（上限 {MAX_MESSAGE} 字）")
    agy = find_agy()
    if not agy:
        yield {"type": "done", "status": "NOT_INSTALLED", "error": status()["hint"], "hint": status()["hint"]}
        return
    if new:
        new_conversation(topic_dir)
    conv = None if new else last_conversation(topic_dir)
    with _LOCK:
        p0 = _RUNNING.get(tid)
        if p0 and p0.poll() is None:
            raise ValueError("这个课题的上一条消息还在处理，先等它结束或点「停止」")
        _RUNNING[tid] = None  # reserve the slot until the process starts
    prompt = build_prompt(base, tid, topic_dir, message, first=conv is None)
    started = time.time()
    _append(topic_dir, {"role": "user", "text": message, "time": _now(), "conversation_id": conv})
    try:
        proc = subprocess.Popen(command(agy, prompt, conv), cwd=str(ROOT), env=engine_env(base),
                                stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                text=True, encoding="utf-8", errors="replace", bufsize=1)
    except OSError as e:
        with _LOCK:
            _RUNNING.pop(tid, None)
        err = f"启动 agy 失败：{e}"
        _append(topic_dir, {"role": "agent", "text": "", "tools": [], "status": "ERROR", "error": err, "time": _now()})
        yield {"type": "done", "status": "ERROR", "error": err}
        return
    with _LOCK:
        _RUNNING[tid] = proc
    q: queue.Queue = queue.Queue()

    def pump(stream, kind):
        for line in stream:
            q.put((kind, line.rstrip("\n")))
        q.put((kind, None))

    threading.Thread(target=pump, args=(proc.stdout, "out"), daemon=True).start()
    threading.Thread(target=pump, args=(proc.stderr, "err"), daemon=True).start()

    text, tools, notices, stderr_tail = _Text(), {}, [], []
    result: dict = {}
    conv_id = conv
    open_streams = 2
    yield {"type": "start", "conversation_id": conv, "continued": bool(conv)}
    while open_streams:
        kind, line = q.get()
        if line is None:
            open_streams -= 1
            continue
        if kind == "err":
            if not line.strip():
                continue
            stderr_tail = (stderr_tail + [line])[-40:]
            if APPROVAL_RE.search(line) or AUTH_RE.search(line):
                notices.append(line)
                yield {"type": "notice", "text": line, "approval": bool(APPROVAL_RE.search(line)),
                       "hint": _hint(line)}
            continue
        try:
            ev = json.loads(line)
        except json.JSONDecodeError:
            continue
        name = ev.get("event")
        if name == "init":
            conv_id = ev.get("conversation_id") or conv_id
            yield {"type": "init", "conversation_id": conv_id,
                   "permission_mode": (ev.get("init") or {}).get("permission_mode")}
        elif name == "step_update":
            su = ev.get("step_update") or {}
            conv_id = su.get("conversation_id") or conv_id
            kind_ = su.get("step_type")
            if kind_ == "agent_response" and su.get("text_delta"):
                yield {"type": "text", "step": su.get("step_index"), "text": text.add(su.get("step_index"), su["text_delta"])}
            elif kind_ == "tool" or su.get("tool_info") or su.get("tool_name"):
                t = _tool_event(su)
                tools[t["step"]] = t
                yield t
        elif name == "result":
            result = ev.get("result") or {}
            conv_id = result.get("conversation_id") or conv_id
    rc = proc.wait()
    with _LOCK:
        if _RUNNING.get(tid) is proc:
            _RUNNING.pop(tid, None)
    st = result.get("status") or ("SUCCESS" if rc == 0 and text.full() else "CANCELED" if rc < 0 else "ERROR")
    err = result.get("error") or ("" if st == "SUCCESS" else "\n".join(stderr_tail[-8:]) or f"agy 退出码 {rc}")
    reply = result.get("response") or text.full()
    hint = _hint(err) or _hint("\n".join(notices))
    approvals = [n for n in notices if APPROVAL_RE.search(n)]
    if approvals and conv_id:
        hint = (hint + " " if hint else "") + (
            f"有一步需要你批准，网页里不能批准：在 Antigravity 桌面端打开这次对话，或在终端运行 "
            f"cd {_display(ROOT)} && agy --conversation {conv_id}，批准后让它继续。")
    row = {"role": "agent", "text": reply, "status": st, "error": "" if st == "SUCCESS" else err,
           "conversation_id": conv_id, "tools": [_slim(t) for t in tools.values()],
           "notices": notices[-10:], "hint": hint, "seconds": round(time.time() - started, 1),
           "time": _now()}
    _append(topic_dir, row)
    yield {"type": "done", **{k: row[k] for k in ("status", "error", "conversation_id", "hint", "seconds")},
           "text": reply}


def _slim(t: dict) -> dict:
    return {k: t[k] for k in ("name", "params", "error", "subagent") if t.get(k)} | {"output": (t.get("output") or "")[:600]}
