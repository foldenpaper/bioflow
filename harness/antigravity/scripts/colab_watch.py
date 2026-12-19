"""盯 Colab：BioFlow 每次 Colab 运行结束（成功、失败或中途出错）都在 <项目目录>/_runs/events.jsonl 记一行，
这里每 30 秒看一眼，有新的一行就把开跑它的那个对话叫醒，让 agent 接着处理（读日志、看待选决策、审稿、告诉你）。

开跑它的对话：工具日志 tool_log.jsonl 里，运行开始前后那条含 `colab_monitor` 和会话名的命令是哪个对话执行的；
对不上就投最近活跃的 BioFlow 对话，再不行就开一个新对话。第一次运行只记住当前位置，不补发以前的旧记录。
sidecar（sidecars/handoff/worker.py）调用 watch_once()。
"""
import json
import os
import time
from datetime import datetime

import handoff_core
import platform_util as pu

STATE = handoff_core.STATE
CURSOR = os.path.join(STATE, "colab_watch.json")
TOOL_LOG = os.path.expanduser(os.environ.get("BIOFLOW_AGENT_LOG", os.path.join(STATE, "tool_log.jsonl")))
EVERY = 30


def bases():
    """项目根目录：钩子给每个 BioFlow 对话存的 base，加上环境变量 BIOFLOW_PROJECTS。"""
    out, seen = [], set()

    def add(b):
        if not b:
            return
        eb = os.path.expanduser(str(b))
        key = pu.norm_path(eb)
        if key and key not in seen and os.path.isdir(eb):
            seen.add(key)
            out.append(eb)

    add(os.environ.get("BIOFLOW_PROJECTS"))
    try:
        for f in os.listdir(handoff_core.SESSIONS):
            if f.endswith(".json"):
                try:
                    with open(os.path.join(handoff_core.SESSIONS, f), encoding="utf-8") as fh:
                        add((json.load(fh) or {}).get("base"))
                except (OSError, ValueError):
                    continue
    except OSError:
        pass
    return out


def _load_cursor():
    try:
        with open(CURSOR, encoding="utf-8") as f:
            return json.load(f)
    except (OSError, ValueError):
        return {}


def _save_cursor(cur):
    os.makedirs(STATE, exist_ok=True)
    tmp = CURSOR + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(cur, f, ensure_ascii=False)
    os.replace(tmp, CURSOR)


def _epoch(iso):
    try:
        return datetime.fromisoformat(str(iso).replace("Z", "+00:00")).timestamp()
    except ValueError:
        return None


def conversation_for(ev, log_path=TOOL_LOG):
    """开跑这次运行的对话：运行开始前 10 分钟到开始后 2 分钟之间，命令里有 colab_monitor（或 bioflow colab）和会话名的那条。"""
    t0 = _epoch(ev.get("started")) or _epoch(ev.get("ended"))
    session = str(ev.get("session") or "")
    if not t0 or not session:
        return None
    best = None
    try:
        with open(log_path, encoding="utf-8") as f:
            for line in f:
                try:
                    r = json.loads(line)
                except ValueError:
                    continue
                cmd = r.get("command") or ""
                t = r.get("t") or 0
                if ("colab_monitor" in cmd or "bioflow colab" in cmd) and " run " in f" {cmd} " and f" {session} " in f" {cmd} " \
                        and t0 - 600 <= t <= t0 + 120 and r.get("conversation_id"):
                    if best is None or abs(t - t0) < abs(best[0] - t0):
                        best = (t, r["conversation_id"])
    except OSError:
        return None
    return best[1] if best else None


def message(ev):
    ok = ev.get("ok")
    head = "成功跑完" if ok else f"没有跑成（退出码 {ev.get('rc')}）"
    proj = ev.get("project") or "（没指定项目）"
    lines = [f"【BioFlow Colab】会话 {ev.get('session')} 上的 {ev.get('script')} {head}。",
             f"项目：{proj}；开始 {ev.get('started') or '?'}，结束 {ev.get('ended')}（UTC）。"]
    if ev.get("log"):
        lines.append(f"日志：{ev['log']}")
    tail = [x for x in ev.get("log_tail") or [] if x.strip()][-8:]
    if tail:
        lines += ["日志最后几行：", *("    " + x[:200] for x in tail)]
    todo = ("请接着做：读日志确认结果；" + (f"跑 `python -m bioflow decide {proj}`，把待选决策告诉用户；"
                                         f"跑 `python -m bioflow review {proj} --step run`；" if ev.get("project") else "")
            + ("用一段话告诉用户结果和下一步。" if ok else "找出失败原因，能修就修了再跑（不要停掉 Colab 机器），修不了如实告诉用户。"))
    lines.append(todo)
    return "\n".join(lines)


def watch_once(now=None, deliver=None):
    """返回这次投出去的条数。deliver 默认是 handoff_core.deliver（测试可替换）。"""
    deliver = deliver or handoff_core.deliver
    cur = _load_cursor()
    sent = 0
    for b in bases():
        f = os.path.join(b, "_runs", "events.jsonl")
        try:
            size = os.path.getsize(f)
        except OSError:
            continue
        pos = cur.get(f)
        if pos is None or pos > size:          # 第一次见到（或文件被换掉）：从末尾开始，不补发旧的
            cur[f] = size
            continue
        if pos == size:
            continue
        with open(f, "rb") as fh:
            fh.seek(pos)
            chunk = fh.read()
        done = chunk.rfind(b"\n") + 1           # 只处理完整的行，半行留到下一轮
        for line in chunk[:done].decode("utf-8", "replace").splitlines():
            try:
                ev = json.loads(line)
            except ValueError:
                continue
            if ev.get("event") != "run_end":
                continue
            conv = conversation_for(ev)
            r = deliver(message(ev), target="new", title=f"Colab {ev.get('session')} 结束", conversation=conv)
            sent += 1 if r.get("ok") else 0
            _log(ev, conv, r)
        cur[f] = pos + done
    _save_cursor(cur)
    return sent


def _log(ev, conv, r):
    try:
        with open(os.path.join(STATE, "colab_watch.log"), "a", encoding="utf-8") as f:
            f.write(json.dumps({"t": time.strftime("%Y-%m-%d %H:%M:%S"), "session": ev.get("session"),
                                "project": ev.get("project"), "conversation": conv, "result": r},
                               ensure_ascii=False) + "\n")
    except OSError:
        pass
