# scripts/origin_data.py —— 文件查看器「出处」五栏的数据：一张图/一张表是怎么来的。
# 由 bioflow_mcp.py 用 BioFlow 自己的 Python 在 BioFlow 仓库里运行：
#     python origin_data.py <文件的完整路径>
# 代码、执行步骤、环境、审稿来自 BioFlow（`bioflow.origin`，读 results/runs/ 的运行记录）；
# 「当时的对话」BioFlow 不知道，这里用插件的工具日志（~/.gemini/bioflow/tool_log.jsonl）
# 按运行的开始时间和脚本名找到是哪个对话的哪条命令跑的，再从那个对话的 transcript 里取出
# 那一轮用户说的话、agent 最后的回答和这一轮执行过的命令。只读：不改任何文件。打印一段 JSON。
import json
import os
import sys
import time
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import platform_util as pu  # noqa: E402

sys.path.insert(0, os.getcwd())   # 在 BioFlow 仓库里运行：没 pip 安装时也能 import bioflow

LOG = os.path.expanduser(os.environ.get("BIOFLOW_AGENT_LOG", "~/.gemini/bioflow/tool_log.jsonl"))
BRAIN = os.path.expanduser(os.environ.get("ANTIGRAVITY_BRAIN", "~/.gemini/antigravity/brain"))
BEFORE = 6 * 3600     # 运行开始前最多往回找 6 小时的命令（Colab 上的长任务从发命令到开始写记录有一段时间）
AFTER = 120           # 命令记录时间可以比运行开始晚一点（时钟差、Colab VM 时间）
MAX_TEXT = 6000


def topic_dir(p: Path) -> Path:
    """文件所在的课题目录：往上找第一个有 results/ 或 plan.yaml 的目录。"""
    for d in [p.parent, *p.parents]:
        if (d / "plan.yaml").exists() or (d / "results" / "runs").is_dir():
            return d
    return p.parent


# ---------------------------------------------------------------- 工具日志 → 哪个对话
def entry_time(e):
    if isinstance(e.get("t"), (int, float)):
        return float(e["t"])
    try:   # 老日志只有本地时间字符串
        return time.mktime(time.strptime(e.get("time", ""), "%Y-%m-%d %H:%M:%S"))
    except (TypeError, ValueError):
        return None


def read_log(limit=50000):
    try:
        with open(LOG, encoding="utf-8") as f:
            lines = f.readlines()[-limit:]
    except OSError:
        return []
    out = []
    for line in lines:
        try:
            e = json.loads(line)
        except ValueError:
            continue
        e["_t"] = entry_time(e)
        if e["_t"] is not None:
            out.append(e)
    return out


def command_of(e):
    return str(e.get("command") or (e.get("what") if e.get("tool") == "run_command" else "") or "")


def keywords(o):
    """能把命令和这次运行对上的词：脚本文件名、argv 里的 .py/.R、项目名、run id。"""
    words = set()
    code = o.get("code") or {}
    script = (code.get("script") or {}).get("path") or ""
    if script:
        words.add(os.path.basename(script))
    for a in code.get("argv") or []:
        a = str(a)
        if a.endswith((".py", ".R", ".r")):
            words.add(os.path.basename(a))
    for r in o.get("runs") or []:
        words.add(r["id"])
    return {w for w in words if w and len(w) > 3}


def match_conversation(o, path, log):
    """在工具日志里找做出这个文件的那条命令（或直接写这个文件的那次改动）。"""
    runs = o.get("runs") or []
    words = keywords(o)
    proj = o.get("project") or ""
    best, best_score = None, 0
    for r in runs:
        t0 = r.get("t_start")
        if not t0:
            continue
        for e in log:
            if e.get("tool") != "run_command" or not e.get("conversation_id"):
                continue
            dt = t0 - e["_t"]
            if dt < -AFTER or dt > BEFORE:
                continue
            cmd = command_of(e)
            score = 1
            if any(w in cmd for w in words):
                score += 10
            if proj and proj in cmd:
                score += 3
            if any(k in cmd for k in ("bioflow", "python", "colab", "Rscript")):
                score += 2
            if e.get("phase") == "start":
                score += 1
            score += max(0.0, 1 - abs(dt) / BEFORE)     # 越接近运行开始越像
            if score > best_score:
                best, best_score = {"entry": e, "run": r["id"], "how": "time"}, score
    if best and best_score < 3:      # 只是时间上挨着、命令看不出关系
        best["how"] = "time-only"
    for e in log:                    # 直接写了这个文件（比如手写的表），比时间更可靠
        if e.get("tool") in ("write_file", "edit_file", "write_to_file", "replace_file_content") and \
                e.get("conversation_id") and pu.same_path(e.get("path") or e.get("what"), str(path)):
            best = {"entry": e, "run": None, "how": "wrote"}
    return best


def transcript_of(conv, log):
    for e in reversed(log):
        if e.get("conversation_id") == conv and e.get("transcript"):
            return e["transcript"]
    guess = os.path.join(BRAIN, conv, ".system_generated", "logs", "transcript.jsonl")
    return guess if os.path.exists(guess) else None


# ---------------------------------------------------------------- transcript → 那一轮的对话
def load_steps(path):
    full = os.path.join(os.path.dirname(path), "transcript_full.jsonl")
    src = full if os.path.exists(full) else path
    steps = []
    try:
        with open(src, encoding="utf-8") as f:
            for line in f:
                try:
                    steps.append(json.loads(line))
                except ValueError:
                    continue
    except OSError:
        return []
    return steps


def is_user(st):
    return st.get("source") in ("USER", "USER_EXPLICIT") or "USER_INPUT" in str(st.get("type", ""))


def call_args(call):
    args = call.get("args") or call.get("arguments") or {}
    if isinstance(args, str):
        try:
            args = json.loads(args)
        except ValueError:
            args = {"CommandLine": args}
    return args if isinstance(args, dict) else {}


def text_of(st):
    for k in ("content", "text", "userInput", "message"):
        v = st.get(k)
        if isinstance(v, str) and v.strip():
            return v
    return ""


def turn_of(steps, command=None, path=None):
    """找到发出这条命令（或写这个文件）的那一轮：那次用户输入、这一轮最后的回答、这一轮的命令。"""
    hit = None
    for i, st in enumerate(steps):
        for call in st.get("tool_calls") or []:
            a = call_args(call)
            if command and str(a.get("CommandLine") or "")[:2000] == command[:2000]:
                hit = i
            elif path and any(pu.same_path(path, v) for v in (a.get("Path"), a.get("TargetFile"), a.get("AbsolutePath")) if v):
                hit = i
    if hit is None:
        return None
    start = next((i for i in range(hit, -1, -1) if is_user(steps[i])), 0)
    end = next((i for i in range(hit + 1, len(steps)) if is_user(steps[i])), len(steps))
    answer, cmds = "", []
    for st in steps[start:end]:
        for call in st.get("tool_calls") or []:
            a = call_args(call)
            if a.get("CommandLine"):
                cmds.append({"command": str(a["CommandLine"])[:2000], "time": st.get("created_at"),
                             "this": st is steps[hit]})
        if st.get("type") == "PLANNER_RESPONSE" and text_of(st):
            answer = text_of(st)
    user = text_of(steps[start]) if is_user(steps[start]) else ""
    return {"user": user[:MAX_TEXT], "answer": answer[:MAX_TEXT], "commands": cmds[-60:],
            "time": steps[start].get("created_at")}


def conversation(o, path):
    log = read_log()
    if not log:
        return {"found": False, "why": "插件的工具日志还是空的：装好插件以后在 Antigravity 里跑的才对得上"}
    m = match_conversation(o, path, log)
    if not m:
        why = ("工具日志里没有这次运行前后的命令：可能是在 Antigravity 外面（终端、Colab 页面）跑的" if o.get("runs")
               else "这个文件没有 BioFlow 运行记录，对不上是哪次对话做的")
        return {"found": False, "why": why}
    e = m["entry"]
    conv = e["conversation_id"]
    out = {"found": True, "conversation_id": conv, "how": m["how"], "run": m["run"],
           "command": command_of(e) or e.get("path") or e.get("what"), "time": e.get("time")}
    tr = transcript_of(conv, log)
    if tr:
        t = turn_of(load_steps(tr), command=e.get("command") or (e.get("what") if e.get("tool") == "run_command" else None),
                    path=e.get("path"))
        if t:
            out.update(t)
        else:
            out["why"] = "对话记录里没找到这条命令（对话可能被清理过）"
    else:
        out["why"] = "找不到这个对话的记录文件"
    # 同一对话在运行前后执行过的命令（transcript 读不到时的执行日志）
    t0 = next((r.get("t_start") for r in o.get("runs") or [] if r["id"] == m["run"]), None) or e["_t"]
    t1 = next((r.get("t_end") for r in o.get("runs") or [] if r["id"] == m["run"]), None) or t0
    near = [x for x in log if x.get("conversation_id") == conv and x.get("tool") == "run_command"
            and x.get("phase") != "start" and t0 - BEFORE <= x["_t"] <= t1 + 600]
    out["tool_log"] = [{"time": x.get("time"), "command": command_of(x)[:2000], "error": x.get("error") or ""}
                       for x in near[-40:]]
    return out


def main():
    pu.ensure_utf8_stdio()
    p = Path(sys.argv[1])
    try:
        from bioflow import origin as og
        o = og.origin(topic_dir(p), p)
    except Exception as e:  # noqa: BLE001
        json.dump({"ok": False, "error": f"bioflow origin 读不了：{e}"}, sys.stdout, ensure_ascii=False)
        return
    o["ok"] = True
    try:
        o["conversation"] = conversation(o, p)
    except Exception as e:  # noqa: BLE001
        o["conversation"] = {"found": False, "why": f"对话对不上：{e}"}
    json.dump(o, sys.stdout, ensure_ascii=False, default=str)


if __name__ == "__main__":
    main()
