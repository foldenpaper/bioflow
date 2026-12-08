#!/usr/bin/env python3
# scripts/bioflow_mcp.py —— 把 BioFlow 的只读命令做成 MCP 工具，给 Antigravity 调用。
#
# MCP 是 agent 和"外部工具"之间的通用协议：引擎启动本脚本，通过 stdin/stdout
# 一行一个 JSON 消息问"你有哪些工具"（tools/list）和"帮我调用某个工具"（tools/call）。
# 这里不依赖任何第三方包，只用 Python 标准库。
#
# 每个工具最后都是在 BioFlow 仓库里跑一条 `python -m bioflow ...`，
# 用的是 BioFlow 自己的 .venv（有的话）。BioFlow 位置默认 ~/code/bioflow，可用 BIOFLOW_DIR 改。
import json
import os
import socket
import subprocess
import sys
import time

def _default_bioflow_dir():
    """`bioflow install-agent` 把装它的 BioFlow 仓库路径写进插件根目录的 bioflow_dir.txt。"""
    f = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "bioflow_dir.txt")
    try:
        with open(f, encoding="utf-8") as fh:
            return fh.read().strip() or "~/code/bioflow"
    except OSError:
        return "~/code/bioflow"


BIOFLOW_DIR = os.path.expanduser(os.environ.get("BIOFLOW_DIR") or _default_bioflow_dir())
MAX_CHARS = 20000   # 输出太长就截断，免得塞满上下文
TIMEOUT = 180       # 秒
HERE = os.path.dirname(os.path.abspath(__file__))
NOTEBOOK_PORT = int(os.environ.get("BIOFLOW_NOTEBOOK_PORT", "8765"))

# ---- 插件视图（MCP App）：桌面端对话旁边的侧栏「BioFlow 驾驶舱」----
# 只用侧栏（aux_pane）：官方文档写明全页视图（global）没有 ui/message，按钮没法把任务交给 agent。
# 视图是 ui/notebook.html，Antigravity App（2.34+）把它放进一个隔离的 iframe；
# 它通过宿主调用下面的 notebook_data / open_notebook 工具拿数据，用 ui/message 把课题交给 agent。
# 命令行和 IDE 不显示视图，只看到 notebook 工具返回的文字。
VIEW_URI = "ui://bioflow/notebook.html"
FILE_URI = "ui://bioflow/fileview.html"   # 文件查看器：图、plan.yaml、decisions.yaml
VIEW_MIME = "text/html;profile=mcp-app"
VIEW_TOOLS = {
    "notebook": {
        "description": "打开 BioFlow 驾驶舱侧栏：课题进度、待选决策、待办。用户说「打开笔记本」时用。",
        "params": {"project": ("string", "可选：课题 id")},
        "required": [],
        "_meta": {"ui": {"resourceUri": VIEW_URI, "visibility": ["model", "app"]},
                  "com.google.antigravity/ui": {"entrypoints": [
                      {"type": "aux_pane", "title": "BioFlow 驾驶舱"}]}},
    },
    "notebook_data": {
        "description": "（视图内部用）笔记本数据。",
        "params": {}, "required": [],
        "_meta": {"ui": {"resourceUri": VIEW_URI, "visibility": ["app"]}},
    },
    "open_notebook": {
        "description": "（视图内部用）启动本机笔记本网页，返回地址。",
        "params": {"project": ("string", "课题 id")}, "required": [],
        "_meta": {"ui": {"resourceUri": VIEW_URI, "visibility": ["app"]}},
    },
}

# 文件查看器（file 入口）：在桌面端点开文件时由宿主调用，模型不用调。
# 宿主只给一个不透露路径的 antigravity-file:// 地址；视图自己读出文件内容，再用 locate_file 找到项目里对应的文件。
# 这三个不加 visibility ["app"]：Antigravity 是否照样从 file 入口调用还没验证过，所以只把说明写到最短。
VIEW_TOOLS.update({
    "figure_view": {
        "description": "（宿主点开 .png 时用）",
        "params": {}, "required": [],
        "_meta": {"ui": {"resourceUri": FILE_URI},
                  "com.google.antigravity/ui": {"entrypoints": [
                      {"type": "file", "title": "BioFlow 图审查", "extensions": [".png"]}]}},
    },
    "yaml_view": {
        "description": "（宿主点开 .yaml 时用）",
        "params": {}, "required": [],
        "_meta": {"ui": {"resourceUri": FILE_URI},
                  "com.google.antigravity/ui": {"entrypoints": [
                      {"type": "file", "title": "BioFlow 方案与决策", "extensions": [".yaml", ".yml"]}]}},
    },
    "table_view": {
        "description": "（宿主点开 .csv/.tsv 时用）",
        "params": {}, "required": [],
        "_meta": {"ui": {"resourceUri": FILE_URI},
                  "com.google.antigravity/ui": {"entrypoints": [
                      {"type": "file", "title": "BioFlow 结果表", "extensions": [".csv", ".tsv"]}]}},
    },
    "handoff": {
        "description": "（视图内部用）把任务交给 agent 对话。",
        "params": {"text": ("string", "交给 agent 的话"), "target": ("string", "current|new"),
                   "title": ("string", "新对话标题")},
        "required": ["text"],
        "_meta": {"ui": {"resourceUri": VIEW_URI, "visibility": ["app"]}},
    },
    "locate_file": {
        "description": "（查看器内部用）按名字、大小、首尾字节找项目文件。",
        "params": {"name": ("string", "文件名"), "size": ("integer", "字节数"),
                   "head": ("string", "开头 base64"), "tail": ("string", "结尾 base64")},
        "required": ["name", "size", "head"],
        "_meta": {"ui": {"resourceUri": FILE_URI, "visibility": ["app"]}},
    },
    "origin_data": {
        "description": "（查看器内部用）一个产出的出处。",
        "params": {"path": ("string", "文件路径")},
        "required": ["path"],
        "_meta": {"ui": {"resourceUri": FILE_URI, "visibility": ["app"]}},
    },
})

P = ("string", "项目名")
P_OPT = ("string", "可选：项目名")
TOOLS = {
    "status": {
        "description": "1 秒快照：项目、未读修改、待办、表和图。只读。",
        "params": {"project": P_OPT},
        "required": [],
        "argv": lambda a: ["status"] + ([a["project"]] if a.get("project") else []),
    },
    "edits": {
        "description": "用户在笔记本里的改动，看完标已读（peek 只看）。",
        "params": {"project": P_OPT, "peek": ("boolean", "只看不标")},
        "required": [],
        "argv": lambda a: ["edits"] + (["--peek"] if a.get("peek") else []) + ([a["project"]] if a.get("project") else []),
    },
    "decisions": {
        "description": "项目决策记录，含等用户选的。只读。",
        "params": {"project": P},
        "required": ["project"],
        "argv": lambda a: ["decisions", a["project"]],
    },
    "gate": {
        "description": "出图前结果检查（重复数、批次、多重校正、伪重复）。",
        "params": {"project": P, "dataset": ("string", "可选：数据集")},
        "required": ["project"],
        "argv": lambda a: ["gate", a["project"]] + (["--dataset", a["dataset"]] if a.get("dataset") else []),
    },
    "review": {
        "description": "统一审稿；给 claims 时把你的回答和结果记录对账。交差前用。只读。",
        "params": {"project": P, "claims": ("string", "可选：回答原文"),
                   "recheck": ("boolean", "先重跑 gate")},
        "required": ["project"],
        "argv": lambda a: ["review", a["project"]] + (["--claims", "-"] if a.get("claims") else [])
        + (["--recheck"] if a.get("recheck") else []),
        "stdin": lambda a: a.get("claims") or "",
        "ok_exit": (0, 1),  # 1 = 有必须修的问题，是审稿结果，不是工具出错
    },
    "memory_brief": {
        "description": "查相关经验、技能、方法卡和项目记录。新课题或改方案前用。",
        "params": {"query": ("string", "课题、步骤或方法卡"), "project": P_OPT,
                   "repo_only": ("boolean", "不扫 Drive")},
        "required": ["query"],
        "argv": lambda a: ["learn", "brief", a["query"]]
        + (["--project", a["project"]] if a.get("project") else [])
        + (["--repo-only"] if a.get("repo_only") else []),
    },
    "methods": {
        "description": "列出/搜索方法卡；给 card 时返回该卡全文和基准分数。只读。",
        "params": {"card": ("string", "卡 id，看全文"),
                   "modality": ("string", "数据类型"), "slot": ("string", "步骤槽位"),
                   "keyword": ("string", "关键词"), "status": ("string", "verified|contract|draft")},
        "required": [],
        "argv": lambda a: ["methods"] + sum(([f"--{k}", a[k]] for k in ("modality", "slot", "keyword", "status") if a.get(k)), []),
        "read": lambda a: [f"methods/{a['card']}/card.yaml", f"methods/{a['card']}/scores.json"] if a.get("card") else None,
    },
    # ---- 以下两个会写文件，权限设成"每次先问"（bioflow install-agent），只写进 BioFlow 规定的入口 ----
    "propose_lesson": {
        "description": "【写】提一条经验到 learn/inbox/ 等用户采纳。必须给出处。",
        "params": {"text": ("string", "一句话"), "why": ("string", "发生了什么"),
                   "applies_to": ("string", "数据类型、步骤或卡"),
                   "source": ("string", "run id、file:line、DOI 或 PMID"),
                   "supersedes": ("string", "可选：替换的经验 id")},
        "required": ["text", "why", "applies_to", "source"],
        "argv": lambda a: ["learn", "propose-lesson", a["text"], "--why", a["why"],
                           "--applies-to", a["applies_to"], "--source", a["source"], "--found-by", "antigravity"]
        + (["--supersedes", a["supersedes"]] if a.get("supersedes") else []),
    },
    "add_todo": {
        "description": "【写】给项目 todo.md 加一条用户待办。",
        "params": {"project": P, "text": ("string", "内容"),
                   "due": ("string", "YYYY-MM-DD"), "important": ("boolean", "重要")},
        "required": ["project", "text"],
        "argv": lambda a: ["note", "todo", a["project"], a["text"]]
        + (["--due", a["due"]] if a.get("due") else []) + (["--important"] if a.get("important") else []),
    },
}

# 0.7.2 起不再列出（省模型读的说明），老对话里缓存的工具名还能调：method_card 并进 methods(card=…)；
# cite_lesson、doctor 用命令行 `bioflow learn cite-lesson`、`bioflow doctor`。下个版本删。
OLD_TOOLS = {
    "method_card": {"required": ["card"], "read": TOOLS["methods"]["read"]},
    "cite_lesson": {"required": ["lesson_id"],
                    "argv": lambda a: ["learn", "cite-lesson", a["lesson_id"]]
                    + (["--project", a["project"]] if a.get("project") else [])
                    + (["--note", a["note"]] if a.get("note") else [])},
    "doctor": {"required": [],
               "argv": lambda a: ["doctor"] + (["--project", a["project"]] if a.get("project") else [])},
}

def python_bin():
    venv = os.path.join(BIOFLOW_DIR, ".venv", "bin", "python")
    return venv if os.path.exists(venv) else sys.executable


def run_bioflow(argv, stdin=None, ok_exit=(0,)):
    if not os.path.isdir(BIOFLOW_DIR):
        return f"找不到 BioFlow 仓库：{BIOFLOW_DIR}（设置环境变量 BIOFLOW_DIR）", True
    try:
        out = subprocess.run([python_bin(), "-m", "bioflow"] + argv, cwd=BIOFLOW_DIR, input=stdin,
                             capture_output=True, text=True, timeout=TIMEOUT)
    except subprocess.TimeoutExpired:
        return f"超时（{TIMEOUT} 秒）：bioflow {' '.join(argv)}", True
    text = (out.stdout or "") + (("\n[stderr]\n" + out.stderr) if out.stderr.strip() else "")
    if len(text) > MAX_CHARS:
        text = text[:MAX_CHARS] + f"\n…（截断，共 {len(text)} 字）"
    return f"$ bioflow {' '.join(argv)}\n(退出码 {out.returncode})\n{text}", out.returncode not in ok_exit


def read_files(rel_paths):
    parts, found = [], False
    for rel in rel_paths:
        path = os.path.realpath(os.path.join(BIOFLOW_DIR, rel))
        if not path.startswith(os.path.realpath(BIOFLOW_DIR) + os.sep):
            return f"不允许读仓库外的文件：{rel}", True
        if os.path.exists(path):
            found = True
            parts.append(f"==> {rel} <==\n" + open(path, encoding="utf-8").read()[:MAX_CHARS])
        else:
            parts.append(f"==> {rel} <==\n（没有这个文件）")
    if not found:
        return "没有这张方法卡。先用 methods 工具列出可用的卡。", True
    return "\n\n".join(parts), False


def notebook_data():
    """跑 scripts/notebook_data.py（用 BioFlow 的 Python），返回 (数据, 错误)。"""
    if not os.path.isdir(BIOFLOW_DIR):
        return None, f"找不到 BioFlow 仓库：{BIOFLOW_DIR}（设置环境变量 BIOFLOW_DIR）"
    env = dict(os.environ, PYTHONPATH=BIOFLOW_DIR + os.pathsep + os.environ.get("PYTHONPATH", ""))
    try:
        out = subprocess.run([python_bin(), os.path.join(HERE, "notebook_data.py")], cwd=BIOFLOW_DIR,
                             capture_output=True, text=True, timeout=120, env=env)
    except subprocess.TimeoutExpired:
        return None, "读取笔记本超时（120 秒）：Google Drive 可能还在同步"
    if out.returncode != 0:
        return None, "读取笔记本失败：\n" + (out.stderr or out.stdout)[-2000:]
    try:
        return json.loads(out.stdout), None
    except json.JSONDecodeError:
        return None, "读取笔记本失败：输出不是 JSON\n" + out.stdout[-1000:]


def notebook_text(data, focus=None):
    lines = [f"BioFlow 笔记本（{data.get('base')}，{data.get('generated')}）"]
    for t in data["topics"]:
        if focus and t["name"] != focus:
            continue
        st = t.get("stats", {})
        lines.append(f"- {t['name']}：{t['topic']} · 步骤 {st.get('steps_done', 0)}/{st.get('steps_total', 0)}"
                     f" · 等你选 {len(t['ask'])} · 待办 {len(t['todos'])}" + (f" · 未读修改 {t['unread_edits']}" if t.get("unread_edits") else ""))
        for d in t["ask"]:
            opts = "、".join(o.get("label", o.get("id", "")) for o in d.get("options") or [])
            lines.append(f"    · 决策「{d['title']}」（key {d['key']}）选项：{opts}；推荐 {d.get('recommended')}")
    if len(lines) == 1:
        lines.append("（没有课题）")
    lines.append("桌面端对话旁的「BioFlow 驾驶舱」侧栏里能看到同样的内容，并能把课题、决策、待办交给你。")
    return "\n".join(lines)


def notebook_up(port):
    try:
        with socket.create_connection(("127.0.0.1", port), timeout=0.5):
            return True
    except OSError:
        return False


def open_notebook(project=None):
    url = f"http://127.0.0.1:{NOTEBOOK_PORT}/" + (f"#/p/{project}" if project else "")
    if not notebook_up(NOTEBOOK_PORT):
        if not os.path.isdir(BIOFLOW_DIR):
            return {"ok": False, "url": url, "error": f"找不到 BioFlow 仓库：{BIOFLOW_DIR}"}
        log_dir = os.path.expanduser("~/.gemini/bioflow")
        os.makedirs(log_dir, exist_ok=True)
        log = open(os.path.join(log_dir, "notebook.log"), "a", encoding="utf-8")
        subprocess.Popen([python_bin(), "-m", "bioflow", "notebook", "--no-open", "--port", str(NOTEBOOK_PORT)],
                         cwd=BIOFLOW_DIR, stdout=log, stderr=log, stdin=subprocess.DEVNULL, start_new_session=True)
        for _ in range(40):
            if notebook_up(NOTEBOOK_PORT):
                break
            time.sleep(0.25)
        else:
            return {"ok": False, "url": url, "error": "笔记本服务没启动起来，看 ~/.gemini/bioflow/notebook.log"}
        return {"ok": True, "url": url, "started": True}
    return {"ok": True, "url": url, "started": False}


def locate_file(args):
    try:
        out = subprocess.run([python_bin(), os.path.join(HERE, "file_data.py"), str(args.get("name", "")),
                              str(int(args.get("size") or 0)), args.get("head") or "", args.get("tail") or ""],
                             cwd=BIOFLOW_DIR, capture_output=True, text=True, timeout=60)
    except subprocess.TimeoutExpired:
        return {"found": False, "error": "在项目目录里找文件超时（60 秒）：Google Drive 可能还在同步"}
    if out.returncode != 0:
        return {"found": False, "error": (out.stderr or out.stdout)[-1500:]}
    try:
        return json.loads(out.stdout)
    except json.JSONDecodeError:
        return {"found": False, "error": out.stdout[-800:]}


def origin_data(args):
    path = str(args.get("path") or "")
    if not path or not os.path.isabs(path):
        return {"ok": False, "error": "要先找到文件的完整路径"}
    try:
        out = subprocess.run([python_bin(), os.path.join(HERE, "origin_data.py"), path],
                             cwd=BIOFLOW_DIR, capture_output=True, text=True, timeout=90)
    except subprocess.TimeoutExpired:
        return {"ok": False, "error": "读出处超时（90 秒）：Google Drive 可能还在同步"}
    if out.returncode != 0:
        return {"ok": False, "error": (out.stderr or out.stdout)[-1500:]}
    try:
        return json.loads(out.stdout)
    except json.JSONDecodeError:
        return {"ok": False, "error": out.stdout[-800:]}


sys.path.insert(0, HERE)
import handoff_core  # noqa: E402


def handoff(args):
    """侧栏的 ui/message 在桌面端没送达，MCP 服务里又拿不到 agentapi 的连接地址（2026-12-05 实测），
    所以交给 sidecar「bioflow/handoff」投递；本进程有地址时（比如以后 Antigravity 给了）直接投。"""
    text, target, title = args.get("text") or "", args.get("target") or "current", args.get("title") or "BioFlow"
    if os.environ.get("ANTIGRAVITY_LS_ADDRESS"):
        return handoff_core.deliver(text, target, title)
    return handoff_core.enqueue(text, target, title)


def call_view_tool(name, args):
    if name == "handoff":
        try:
            r = handoff(args)
        except (OSError, subprocess.TimeoutExpired) as e:
            r = {"ok": False, "error": str(e)}
        return {"content": [{"type": "text", "text": "已交给 agent" if r["ok"] else r["error"]}],
                "structuredContent": r, "isError": False}
    if name in ("figure_view", "yaml_view", "table_view"):
        f = args.get("file") or {}
        return {"content": [{"type": "text", "text": f"打开 {f.get('name', '文件')}"}],
                "structuredContent": {"file": f}, "isError": False}
    if name == "locate_file":
        r = locate_file(args)
        text = r.get("rel") or r.get("error") or "不是 BioFlow 项目里的文件"
        return {"content": [{"type": "text", "text": text}], "structuredContent": r, "isError": False}
    if name == "origin_data":
        r = origin_data(args)
        text = r.get("error") or (f"出处：{len(r.get('runs') or [])} 次运行" if r.get("recorded") else (r.get("note") or "没有运行记录"))
        return {"content": [{"type": "text", "text": text}], "structuredContent": r, "isError": False}
    if name == "open_notebook":
        r = open_notebook(args.get("project"))
        text = (f"完整笔记本：{r['url']}" + ("（刚启动）" if r.get("started") else "")) if r["ok"] else r["error"]
        return {"content": [{"type": "text", "text": text}], "structuredContent": r, "isError": not r["ok"]}
    data, err = notebook_data()
    if err:
        return {"content": [{"type": "text", "text": err}], "isError": True}
    data["focus"] = args.get("project")
    text = notebook_text(data, args.get("project")) if name == "notebook" else f"{len(data['topics'])} 个课题"
    return {"content": [{"type": "text", "text": text}], "structuredContent": data, "isError": False}


def view_html(name="notebook.html"):
    with open(os.path.join(HERE, "..", "ui", name), encoding="utf-8") as f:
        return f.read()


def tool_list():
    tools = []
    for name, t in list(TOOLS.items()) + list(VIEW_TOOLS.items()):
        props = {k: {"type": typ, "description": desc} for k, (typ, desc) in t["params"].items()}
        entry = {"name": name, "description": t["description"],
                 "inputSchema": {"type": "object", "properties": props, "required": t["required"]}}
        if "_meta" in t:
            entry["_meta"] = t["_meta"]
        tools.append(entry)
    return tools


def handle(msg):
    method, mid = msg.get("method"), msg.get("id")
    if mid is None:          # 通知（如 notifications/initialized），不用回答
        return None
    if method == "initialize":
        version = (msg.get("params") or {}).get("protocolVersion", "2025-06-18")
        result = {"protocolVersion": version, "capabilities": {"tools": {}, "resources": {}},
                  "serverInfo": {"name": "bioflow", "version": "0.1.0"}}
    elif method == "ping":
        result = {}
    elif method == "tools/list":
        result = {"tools": tool_list()}
    elif method == "resources/list":
        result = {"resources": [{"uri": VIEW_URI, "name": "BioFlow 驾驶舱", "mimeType": VIEW_MIME,
                                 "description": "课题、决策、待办，一键交给 agent"},
                                {"uri": FILE_URI, "name": "BioFlow 文件查看器", "mimeType": VIEW_MIME,
                                 "description": "图审查、方案、决策"}]}
    elif method == "resources/read":
        uri = (msg.get("params") or {}).get("uri")
        files = {VIEW_URI: "notebook.html", FILE_URI: "fileview.html"}
        if uri not in files:
            return {"jsonrpc": "2.0", "id": mid, "error": {"code": -32002, "message": f"没有这个资源：{uri}"}}
        result = {"contents": [{"uri": uri, "mimeType": VIEW_MIME, "text": view_html(files[uri]),
                                "_meta": {"ui": {"prefersBorder": False}}}]}
    elif method == "tools/call":
        params = msg.get("params") or {}
        name, args = params.get("name"), params.get("arguments") or {}
        if name in VIEW_TOOLS:
            return {"jsonrpc": "2.0", "id": mid, "result": call_view_tool(name, args)}
        t = TOOLS.get(name) or OLD_TOOLS.get(name)
        if t is None:
            return {"jsonrpc": "2.0", "id": mid, "error": {"code": -32602, "message": f"没有这个工具：{name}"}}
        missing = [k for k in t["required"] if not args.get(k)]
        if missing:
            text, err = f"缺少参数：{', '.join(missing)}", True
        elif "read" in t and t["read"](args):
            text, err = read_files(t["read"](args))
        else:
            text, err = run_bioflow(t["argv"](args), t["stdin"](args) if "stdin" in t else None, t.get("ok_exit", (0,)))
        result = {"content": [{"type": "text", "text": text}], "isError": err}
    else:
        return {"jsonrpc": "2.0", "id": mid, "error": {"code": -32601, "message": f"不支持：{method}"}}
    return {"jsonrpc": "2.0", "id": mid, "result": result}


def main():
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        try:
            reply = handle(json.loads(line))
        except Exception as e:  # 出错也要回答，不能让引擎干等
            reply = {"jsonrpc": "2.0", "id": None, "error": {"code": -32603, "message": str(e)}}
        if reply is not None:
            sys.stdout.write(json.dumps(reply, ensure_ascii=False) + "\n")
            sys.stdout.flush()


if __name__ == "__main__":
    main()
