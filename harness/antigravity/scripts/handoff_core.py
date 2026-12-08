"""把驾驶舱里点的任务投进 Antigravity 对话（agentapi）。MCP 服务和 sidecar 共用。

agentapi 要靠环境变量 ANTIGRAVITY_LS_ADDRESS 找到正在运行的 Antigravity，
Antigravity 只给 sidecar 进程这个变量、不给 MCP 服务（2026-12-05 在 Mac 上实测），
所以 MCP 服务把任务写进 outbox/，由 sidecar「handoff」取出来投递。
"""
import json
import os
import shutil
import subprocess
import time

STATE = os.path.expanduser(os.environ.get("BIOFLOW_AGENT_HOME", "~/.gemini/bioflow"))
SESSIONS = os.path.expanduser(os.environ.get("BIOFLOW_AGENT_STATE", os.path.join(STATE, "sessions")))
OUTBOX = os.path.expanduser(os.environ.get("BIOFLOW_AGENT_OUTBOX", os.path.join(STATE, "outbox")))
HEARTBEAT = os.path.join(OUTBOX, ".worker_alive")
CANDIDATES = [os.environ.get("AGENTAPI", ""), "agentapi", "~/.gemini/antigravity/bin/agentapi",
              "~/.gemini/antigravity-ide/bin/agentapi", "~/.gemini/antigravity-cli/bin/agentapi"]


def agentapi_bin():
    for c in CANDIDATES:
        if not c:
            continue
        p = shutil.which(c) if "/" not in c else os.path.expanduser(c)
        if p and os.access(p, os.X_OK):
            return p
    return None


def recent_conversation(max_age=6 * 3600):
    """钩子给每个 BioFlow 对话记了状态文件，用到时会刷新修改时间；取最近活跃的那个。"""
    try:
        files = [os.path.join(SESSIONS, f) for f in os.listdir(SESSIONS) if f.endswith(".json") and f != "smoke-test.json"]
    except OSError:
        return None
    files = [f for f in files if time.time() - os.path.getmtime(f) < max_age]
    return os.path.basename(max(files, key=os.path.getmtime))[:-5] if files else None


def _run(cmd):
    out = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
    return out.returncode == 0, (out.stdout if out.returncode == 0 else (out.stderr or out.stdout)).strip()[-400:]


def deliver(text, target="current", title="BioFlow", conversation=None):
    """直接调 agentapi。只有带 ANTIGRAVITY_LS_ADDRESS 的进程（sidecar）里才能成功。
    conversation 给了就先投那个对话（比如开跑 Colab 的那个），投不进再按 target 走。"""
    exe = agentapi_bin()
    if not exe:
        return {"ok": False, "error": "没找到 Antigravity 的 agentapi"}
    tried = []
    if target == "current" or conversation:
        conv = conversation or recent_conversation()
        if conv:
            for cmd in ([exe, "send-message", "--as-user", conv, text], [exe, "send-message", conv, text]):
                ok, out = _run(cmd)
                if ok:
                    return {"ok": True, "how": "current", "conversation_id": conv, "output": out}
                tried.append(f"send-message 失败：{out}")
    ok, out = _run([exe, "new-conversation", f"--title={title}", "--", text])
    if ok:
        return {"ok": True, "how": "new", "output": out, "notes": tried}
    tried.append(f"new-conversation 失败：{out}")
    return {"ok": False, "error": "；".join(tried)}


def worker_alive(max_age=10):
    try:
        return time.time() - os.path.getmtime(HEARTBEAT) < max_age
    except OSError:
        return False


def enqueue(text, target="current", title="BioFlow", wait=20):
    """MCP 服务用：写进 outbox，等 sidecar 投递完回结果。"""
    if not worker_alive():
        return {"ok": False, "error": "后台投递助手（sidecar bioflow/handoff）没在运行：重新跑一次 python -m bioflow install-agent，"
                                      "再完全退出并重开 Antigravity"}
    os.makedirs(OUTBOX, exist_ok=True)
    rid = time.strftime("%Y%m%d-%H%M%S-") + str(os.getpid())
    tmp = os.path.join(OUTBOX, rid + ".tmp")
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump({"text": text, "target": target, "title": title, "at": time.time()}, f, ensure_ascii=False)
    os.replace(tmp, os.path.join(OUTBOX, rid + ".json"))
    res = os.path.join(OUTBOX, rid + ".result")
    end = time.time() + wait
    while time.time() < end:
        if os.path.exists(res):
            with open(res, encoding="utf-8") as f:
                r = json.load(f)
            os.remove(res)
            return r
        time.sleep(0.3)
    return {"ok": False, "error": f"后台投递助手 {wait} 秒没回应（任务还在 outbox 里，它恢复后会补发）"}


def work_once():
    """sidecar 用：处理 outbox 里所有任务，返回处理了几个。"""
    os.makedirs(OUTBOX, exist_ok=True)
    with open(HEARTBEAT, "w") as f:
        f.write(str(time.time()))
    n = 0
    for name in sorted(os.listdir(OUTBOX)):
        if not name.endswith(".json"):
            continue
        p = os.path.join(OUTBOX, name)
        try:
            with open(p, encoding="utf-8") as f:
                job = json.load(f)
            os.remove(p)
        except (OSError, json.JSONDecodeError):
            continue
        try:
            r = deliver(job.get("text", ""), job.get("target", "current"), job.get("title") or "BioFlow")
        except (OSError, subprocess.TimeoutExpired) as e:
            r = {"ok": False, "error": str(e)}
        if time.time() - job.get("at", 0) > 600:      # 太旧的任务（比如隔夜）不再投递
            r = {"ok": False, "error": "任务超过 10 分钟没投出去，已丢弃"} if not r.get("ok") else r
        with open(p[:-5] + ".result", "w", encoding="utf-8") as f:
            json.dump(r, f, ensure_ascii=False)
        n += 1
    return n
