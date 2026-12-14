#!/usr/bin/env python3
# scripts/bioflow_hooks.py —— BioFlow 插件的三个"自动"钩子（hooks.json 里注册），只用 Python 标准库。
#
#   session-start  开工自动注入：新对话一开始就跑一次 `bioflow status --json`，把项目现状
#                  （进度、未读修改、待你选的决策、待办）当作系统消息交给 agent，省掉"先去看看"。
#   pre-tool       硬规则拦截：在 agent 真正执行命令或改文件之前检查一遍 BioFlow 的硬规则，
#                  该问你的强制弹确认（force_ask），绝对不许的直接拒绝（deny）。
#   stop           收尾审稿：每次回答完，对涉及的项目跑 `bioflow review`（把关、图、报告、引用、
#                  论文、决策 + 把这一轮的回答和实际记录对账）；本轮新出的必须修问题让它接着修一轮
#                  （每轮只追一次，不会死循环），结果都写进驾驶舱「审稿」卡片。
#
# 约定（Antigravity hooks 文档）：事件 JSON 从 stdin 进来，回答 JSON 打到 stdout，退出码必须是 0。
# 任何意外都回答"放行"的默认值，绝不卡住引擎。插件目录只读，状态写到 ~/.gemini/bioflow/。
import json
import os
import re
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import platform_util as pu  # noqa: E402

BIOFLOW_DIR = pu.resolve_bioflow_dir()
STATE_DIR = os.path.expanduser(os.environ.get("BIOFLOW_AGENT_STATE", "~/.gemini/bioflow/sessions"))
MAX_INJECT = 3500      # 注入的文字上限（字符），免得塞满上下文
STATUS_TIMEOUT = 45 if os.name == "nt" else 20


# ---------------------------------------------------------------- 公共小工具
def python_bin():
    return pu.python_bin(BIOFLOW_DIR)


def bioflow(argv, timeout=STATUS_TIMEOUT):
    """在 BioFlow 仓库里跑 `python -m bioflow ...`，返回 (退出码, 输出)。"""
    try:
        out = subprocess.run([python_bin(), "-m", "bioflow"] + argv, cwd=BIOFLOW_DIR,
                             capture_output=True, text=True, encoding="utf-8", errors="replace",
                             timeout=timeout, env=pu.utf8_env(), **pu.no_window_kwargs())
        return out.returncode, (out.stdout or "") + (out.stderr or "")
    except (OSError, subprocess.TimeoutExpired) as e:
        return 1, str(e)


def real(p):
    return pu.norm_path(p)


def under(path, root):
    return pu.under(path, root)


def state_path(conv):
    safe = re.sub(r"[^A-Za-z0-9_.-]", "_", conv or "unknown")
    return os.path.join(STATE_DIR, safe + ".json")


def load_state(conv):
    try:
        with open(state_path(conv), encoding="utf-8") as f:
            return json.load(f)
    except (OSError, ValueError):
        return {}


def save_state(conv, data):
    try:
        os.makedirs(STATE_DIR, exist_ok=True)
        with open(state_path(conv), "w", encoding="utf-8") as f:
            json.dump(data, f, ensure_ascii=False)
    except OSError:
        pass


def is_bioflow_workspace(paths, bases):
    """只在 BioFlow 相关的工作区里起作用：BioFlow 仓库本身、项目目录、或看起来像 BioFlow 项目的文件夹。"""
    base_list = [bases] if isinstance(bases, str) else [b for b in (bases or []) if b]
    for p in paths:
        if not p:
            continue
        if under(p, BIOFLOW_DIR) or any(under(p, b) for b in base_list):
            return True
        parts = [seg.lower() for seg in re.split(r"[/\\]+", str(p)) if seg]
        if "bioflow_projects" in parts:
            return True
        if os.path.exists(os.path.join(p, "bioflow", "__init__.py")) and os.path.exists(os.path.join(p, "methods")):
            return True
        if os.path.exists(os.path.join(p, "progress.md")) and os.path.exists(os.path.join(p, "plan.yaml")):
            return True
        if os.path.exists(os.path.join(p, "project.json")) and (
            os.path.exists(os.path.join(p, "plan.yaml"))
            or os.path.exists(os.path.join(p, "datasets.yaml"))
            or os.path.exists(os.path.join(p, "progress.md"))
        ):
            return True
    return False


def project_of(paths, base):
    """工作区就在某个项目（或其课题）里时，返回项目 id，如 demo 或 demo/topics/xx → demo/xx。"""
    if not base:
        return None
    base_real = os.path.realpath(os.path.expanduser(base))
    for p in paths:
        if under(p, base) and not pu.same_path(p, base):
            p_real = os.path.realpath(os.path.expanduser(p))
            parts = os.path.relpath(p_real, base_real).split(os.sep)
            if len(parts) >= 3 and parts[1] == "topics":
                return f"{parts[0]}/{parts[2]}"
            return parts[0]
    return None


# ---------------------------------------------------------------- 1. 开工自动注入
def summarize(status, focus, in_repo=True):
    env, projects = status.get("env") or {}, status.get("projects") or []
    lines = [f"BioFlow {env.get('version', '?')} · 项目目录 {env.get('projects_base', '?')}"]
    colab = (env.get("colab") or {}).get("named_sessions") or []
    if colab:
        lines.append("Colab 命名会话：" + ", ".join(map(str, colab)) + "（不要自动停掉）")
    if not (env.get("rclone_gdrive") or {}).get("ok", True):
        lines.append("rclone gdrive 未配好：Colab 运行不能直连 Drive。")
    act, rest = [], []
    for p in projects:
        flags = []
        if p.get("pending_asks"):
            flags.append(f"{p['pending_asks']} 个决策等用户选")
        if p.get("unread_edits"):
            flags.append(f"{p['unread_edits']} 处用户改动未读")
        if p.get("todo_open"):
            flags.append(f"{p['todo_open']} 条待办")
        here = bool(focus) and p.get("id") == focus
        row = (f"- {'★当前工作区 ' if here else ''}{p.get('id')}：{p.get('topic') or ''} · "
               f"方案 {p.get('plan_status', '-')} · 步骤 {p.get('steps_done', 0)}/{p.get('steps_total', 0)} · "
               f"图 {p.get('n_figures', 0)}" + (" · " + "，".join(flags) if flags else ""))
        (act if flags or here else rest).append(row)
    head = ["【BioFlow 开工快照】（插件在对话开始时自动运行了 `python -m bioflow status --json`，不必再跑一遍）"] + lines
    if act:
        head += ["当前工作区和需要先处理的（有未读改动先用 status 工具看（edits），有待选决策先转告用户）："] + act
    if rest:
        head += ["其他项目："] + rest
    if in_repo:
        head.append("按仓库 AGENTS.md：先读 LESSONS.md；分析某种组学时读对应的组学技能（bioflow-bulk、bioflow-single-cell …）。")
    else:
        head.append(f"当前工作区不在 BioFlow 仓库内：先读 {BIOFLOW_DIR}/AGENTS.md 和 {BIOFLOW_DIR}/LESSONS.md"
                    f"（命令在 {BIOFLOW_DIR} 用 {python_bin()} -m bioflow 运行）；分析某种组学时读对应的组学技能。")
    head.append("开始回答前先调用一次 BioFlow 的 `notebook` 工具（参数 project 填★当前工作区的项目，没有就不填），"
                "在对话旁打开「BioFlow 驾驶舱」侧栏；同一对话里不要重复打开。")
    text = "\n".join(head)
    return text if len(text) <= MAX_INJECT else text[:MAX_INJECT] + "\n…（已截断，完整内容用 status 工具）"


def sync_skills():
    """技能只有一份：BioFlow 仓库的 skills/*.md。插件里的 skills/<name>/SKILL.md 是它的副本，
    每次开新对话对一遍，仓库改过就覆盖（新技能下次开对话或重开 App 时生效）。返回更新了的技能名。"""
    src = os.path.join(BIOFLOW_DIR, "skills")
    dst = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "skills")
    changed = []
    if not os.path.isdir(src):
        return changed
    for f in sorted(os.listdir(src)):
        if not f.endswith(".md"):
            continue
        try:
            with open(os.path.join(src, f), encoding="utf-8") as fh:
                text = fh.read()
        except OSError:
            continue
        m = re.match(r"---\r?\n(.*?)\r?\n---\r?\n", text, re.S)
        n = re.search(r"^name:\s*(\S+)", m.group(1), re.M) if m else None
        if not n or not re.fullmatch(r"[a-z0-9]+(-[a-z0-9]+)*", n.group(1)):
            continue
        target = os.path.join(dst, n.group(1), "SKILL.md")
        try:
            with open(target, encoding="utf-8") as fh:
                if fh.read() == text:
                    continue
        except OSError:
            pass
        try:
            os.makedirs(os.path.dirname(target), exist_ok=True)
            with open(target, "w", encoding="utf-8") as fh:
                fh.write(text)
            changed.append(n.group(1))
        except OSError:
            pass
    return changed


def session_start(event):
    conv = event.get("conversationId")
    paths = [p for p in (event.get("workspacePaths") or [event.get("cwd") or ""]) if p]
    if not is_bioflow_workspace(paths, pu.guess_projects_bases()):
        return {}
    code, out = bioflow(["status", "--json"])
    try:
        status = json.loads(out[out.index("{"):]) if code == 0 else None
    except ValueError:
        status = None
    base = ((status or {}).get("env") or {}).get("projects_base") or os.environ.get("BIOFLOW_PROJECTS")
    if base and not os.environ.get("BIOFLOW_PROJECTS"):
        pu.save_config_patch({"projects_base": base})
    if not is_bioflow_workspace(paths, base):
        return {}
    synced = sync_skills()
    ids = [p.get("id") for p in (status or {}).get("projects") or [] if p.get("id")]
    save_state(conv, {"start": time.time(), "base": base, "workspace": paths, "projects": ids})
    in_repo = any(under(p, BIOFLOW_DIR) for p in paths)
    if status is None:
        msg = ("【BioFlow】插件没能自动读取工作台状态（`bioflow status` 出错或超时），"
               "开工前请先用 status 工具看一下。错误：" + out.strip()[-400:])
        if not in_repo:
            msg += f"\n当前工作区不在 BioFlow 仓库内：先读 {BIOFLOW_DIR}/AGENTS.md 和 {BIOFLOW_DIR}/LESSONS.md。"
    else:
        msg = summarize(status, project_of(paths, base), in_repo=in_repo)
    if synced:
        skills_dir = os.path.join(BIOFLOW_DIR, "skills")
        msg += ("\n技能已按 BioFlow 仓库更新：" + "、".join(synced)
                + f"。这次对话里先直接读 {skills_dir} 下的原文件，下次开对话自动生效。")
    return {"injectSteps": [{"systemMessage": {"systemMessage": msg}}]}


# ---------------------------------------------------------------- 2. 硬规则拦截
# 每条规则：(说明, 判断函数, 决定)。按顺序，第一条命中的生效；都不命中就交回正常权限流程（allow）。
PROTECTED_FILES = [
    (r"(^|/)style\.json$", "改 style.json（全局配色/字体）要先给用户看、等用户同意"),
    (r"(^|/)styles/", "改 styles/ 里的配色/字体要先给用户看、等用户同意"),
    (r"(^|/)LESSONS\.md$", "LESSONS.md 只收用户确认过的经验：新经验请用 propose_lesson 进 learn/inbox/"),
    (r"(^|/)methods/[^/]+/(card\.yaml|run\.py|run\.R)$", "新增/修改方法卡要用户同意（AGENTS.md：添加方法卡要问）"),
    (r"(^|/)bioflow/rules\.py$", "rules.py 决定每一步默认方法，改动要用户同意"),
    (r"(^|/)decisions\.yaml$", "决策只在用户回答后用 `bioflow decide <项目> --resolve` 记录，不要手改 decisions.yaml"),
    (r"(^|/)learn/retired_lessons\.md$", "退役经验只追加、不删除，改动要用户同意"),
]

COMMAND_RULES = [
    # (正则, 决定, 原因)
    (r"--transfer\s+upload", "deny",
     "Colab 数据走 VM 上的 rclone，绝不退回 --transfer upload 经本机中转（AGENTS.md）。"),
    (r"\bcolab\s+stop\b|(colab_monitor|bioflow\s+colab)\b.*\s--stop\b", "force_ask",
     "不自动停止/释放命名的 Colab 运行时，只有用户明确要求才停。"),
    (r"\bgit\s+push\b", "force_ask", "推送到共享远端要用户点头（AGENTS.md）。"),
    (r"\bgit\s+(reset\s+--hard|clean\s+-[a-z]*f|checkout\s+--\s|push\s+.*--force)", "force_ask",
     "会丢掉未提交的改动或改写历史，要用户确认。"),
    (r"(?:\brm\s+-[a-z]*r[a-z]*\b|\bRemove-Item\b|\bri\b|\brmdir\b|\brd\b|\bdel\b).*(bioflow_projects|/data/|/results/|raw)", "force_ask",
     "要删除项目数据或结果目录：数据和结果不可随便删，要用户确认（可改用 `bioflow fig archive put`）。"),
    (r"\bbioflow\s+(?:decisions|decide)\b.*--resolve\b", "force_ask",
     "记录决策前确认：这必须是用户亲口给出的选择。"),
    (r"--dangerously-skip-permissions", "deny", "不允许跳过权限检查。"),
]


def _check_protected_path(path):
    norm = str(path or "").replace("\\", "/")
    for pat, why in PROTECTED_FILES:
        if re.search(pat, norm, re.I if os.name == "nt" else 0):
            return "force_ask", f"BioFlow 硬规则：{why}。文件：{norm}"
    return None


def _apply_edit_paths(args):
    cwd = str(args.get("cwd") or "")
    edits = args.get("edits")
    if isinstance(edits, str):
        try:
            edits = json.loads(edits)
        except ValueError:
            edits = []
    paths = []
    for item in edits if isinstance(edits, list) else []:
        if isinstance(item, dict) and item.get("path"):
            p = str(item["path"])
            paths.append(p if os.path.isabs(p) or not cwd else os.path.join(cwd, p))
    return paths


def check_tool(name, args):
    if name in ("write_file", "edit_file"):
        return _check_protected_path(args.get("Path"))
    if name == "mcp_agy-fast_fast_apply_edits":
        for p in _apply_edit_paths(args):
            hit = _check_protected_path(p)
            if hit:
                return hit
        return None
    if name == "run_command":
        cmd = str(args.get("CommandLine") or "")
        cmd_norm = cmd.replace("\\", "/")
        for pat, decision, why in COMMAND_RULES:
            if re.search(pat, cmd_norm, re.I):
                return decision, f"BioFlow 硬规则：{why}"
        writes = re.search(
            r"\b(sed|perl)\s+-[a-z]*i|\btee\b|\bmv\b|\bcp\b|\brm\b|\btruncate\b"
            r"|\bSet-Content\b|\bAdd-Content\b|\bOut-File\b|\bCopy-Item\b|\bMove-Item\b|\bRemove-Item\b"
            r"|\bmove\b|\bcopy\b|\bdel\b|\bren\b",
            cmd_norm, re.I,
        )
        for pat, why in PROTECTED_FILES:
            body = pat.replace("(^|/)", "").rstrip("$")
            mentioned = re.search(r"(^|[/\s'\"])" + body, cmd_norm, re.I if os.name == "nt" else 0)
            redirected = re.search(r">>?\s*['\"]?\S*" + body, cmd_norm, re.I if os.name == "nt" else 0)
            if mentioned and (writes or redirected):
                return "force_ask", f"BioFlow 硬规则：{why}。命令：{cmd[:200]}"
    return None


def touch(conv):
    """标记这个对话刚刚还在用：驾驶舱「发到当前对话」找最近活跃的 BioFlow 对话。"""
    try:
        os.utime(state_path(conv))
    except OSError:
        pass


def pre_tool(event):
    call = event.get("toolCall") or {}
    args = call.get("args") or {}
    if call.get("name") == "run_command":
        log_start(event)
    # 只管 BioFlow 的对话（开工钩子认出来并记了状态的），或者直接动 BioFlow 仓库文件的操作
    st = load_state(event.get("conversationId"))
    if st:
        touch(event.get("conversationId"))
    touched_repo = under(str(args.get("Path") or ""), BIOFLOW_DIR) or any(
        under(p, BIOFLOW_DIR) for p in _apply_edit_paths(args)
    )
    if not st and not touched_repo:
        return {"decision": "allow"}
    hit = check_tool(call.get("name") or "", args)
    if not hit:
        return {"decision": "allow"}
    decision, reason = hit
    return {"decision": decision, "reason": reason}


def log_start(event):
    """命令开始前在工具日志记一行（phase=start，带对话和 transcript 路径），给「出处」按时间对上运行。"""
    try:
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        import log_tool
        log_tool.log_line(event, "start")
    except Exception:  # noqa: BLE001 —— 记不了日志也不能挡命令
        pass


# ---------------------------------------------------------------- 3. 收尾审稿（bioflow review）
# 每次 agent 回答完：读这一轮的最后一条回答和执行过的命令，对每个涉及的项目跑一次
# `bioflow review --claims 回答 --since 本轮开始 --commands 命令`，把结果写到 results/review/latest.json
# （驾驶舱显示）。本轮新出的问题（对账不上、本轮新图/报告/论文没过检查）才让 agent 接着修一轮，
# 每轮最多追一次；老问题和"等用户选"只在驾驶舱里显示，不打断。
REVIEW_TIMEOUT = 60
REVIEW_BUDGET = 70     # 秒：几个项目加起来最多审这么久（hooks.json 里 Stop 超时 120 秒）
TURN_SECTIONS = ("claims", "figures")              # 这一轮做的事，出问题就让 agent 修
FILE_SECTIONS = {"report": "report", "citations": "report", "paper": "paper"}   # 这一轮改过这些文件才算


def recent_files(base, since, limit=400):
    """项目目录里 since 之后新写的图、报告和论文稿（只看这几类目录，走得快）。"""
    figs, docs = [], []
    if not base or not os.path.isdir(base):
        return figs, docs
    seen = 0
    for root, dirs, files in os.walk(base):
        rel = os.path.relpath(root, base)
        depth = 0 if rel == "." else rel.count(os.sep) + 1
        dirs[:] = [d for d in dirs if not d.startswith((".", "_")) and d not in ("data", "plot_data", "scripts", "runs", "review", "adhoc", "tables")]
        if depth > 6:
            dirs[:] = []
            continue
        for f in files:
            seen += 1
            if seen > 20000:
                return figs[:limit], docs
            p = os.path.join(root, f)
            try:
                if os.path.getmtime(p) < since:
                    continue
            except OSError:
                continue
            if os.path.join("results", "figures") in root and f.endswith(".png"):
                figs.append(p)
            elif os.path.basename(root) in ("report", "paper") and f.endswith(".md"):
                docs.append(p)
    return figs[:limit], docs


def project_id_from(path, base):
    parts = os.path.relpath(path, base).split(os.sep)
    if len(parts) >= 3 and parts[1] == "topics":
        return f"{parts[0]}/{parts[2]}"
    return parts[0]


def _iso_ts(s):
    try:
        from datetime import datetime
        return datetime.fromisoformat(str(s).replace("Z", "+00:00")).timestamp()
    except (TypeError, ValueError):
        return None


def last_turn(transcript_path):
    """这一轮（最后一次用户输入之后）的最后一条回答、执行过的命令、开始时间。读不到就返回空。"""
    if not transcript_path:
        return "", [], None
    full = os.path.join(os.path.dirname(transcript_path), "transcript_full.jsonl")
    path = full if os.path.exists(full) else transcript_path
    steps = []
    try:
        with open(path, encoding="utf-8") as f:
            for line in f:
                try:
                    steps.append(json.loads(line))
                except ValueError:
                    continue
    except OSError:
        return "", [], None
    start = 0
    for i, st in enumerate(steps):
        if st.get("source") == "USER" or "USER_INPUT" in str(st.get("type", "")):
            start = i
    turn = steps[start:]
    answer, cmds = "", []
    for st in turn:
        for call in st.get("tool_calls") or []:
            args = call.get("args") or call.get("arguments") or {}
            if isinstance(args, str):
                try:
                    args = json.loads(args)
                except ValueError:
                    args = {"CommandLine": args}
            cmd = args.get("CommandLine") or args.get("command") or args.get("Command")
            if cmd:
                cmds.append(str(cmd))
        if st.get("type") == "PLANNER_RESPONSE" and st.get("status", "DONE") == "DONE" and (st.get("content") or "").strip():
            answer = st["content"]
    t0 = _iso_ts(turn[0].get("created_at")) if turn else None
    return answer, cmds, t0


def run_review(project, answer, cmds, since, kinds=()):
    """跑 `bioflow review`，返回解析后的 JSON（失败返回 None）。
    报告/引用/论文检查要读全部结果表（Drive 上很慢），只在这一轮改过它们时跑，其余沿用上次完整审稿的结果。"""
    import tempfile
    only = ["claims", "gate", "quality", "figures", "conclusions", "decisions"]
    if "report" in kinds:
        only += ["report", "citations"]
    if "paper" in kinds:
        only.append("paper")
    with tempfile.TemporaryDirectory() as td:
        argv = ["review", project, "--json", "--since", str(since), "--only", ",".join(only)]
        if answer:
            cf = os.path.join(td, "answer.md")
            with open(cf, "w", encoding="utf-8") as f:
                f.write(answer)
            argv += ["--claims", cf]
        if cmds:
            mf = os.path.join(td, "commands.txt")
            with open(mf, "w", encoding="utf-8") as f:
                f.write("\n".join(c.replace("\n", " ") for c in cmds))
            argv += ["--commands", mf]
        code, out = bioflow(argv, timeout=REVIEW_TIMEOUT)
    try:
        return json.loads(out[out.index("{"):])
    except ValueError:
        return None


def turn_problems(res, touched_kinds):
    """这一轮该修的：对账和本轮新图的 block；报告/论文只在本轮改过时算。"""
    out = []
    for i in res.get("groups") or res.get("items") or []:   # groups：同类问题合成一行（×N）
        if i.get("level") != "block" or i.get("carried"):
            continue
        sec = i.get("section")
        if sec in TURN_SECTIONS or FILE_SECTIONS.get(sec) in touched_kinds:
            out.append(i)
    return out


def stop(event):
    if event.get("terminationReason") not in (None, "", "NO_TOOL_CALL"):
        return {"decision": "stop"}
    conv = event.get("conversationId")
    st = load_state(conv)
    if not st:
        return {"decision": "stop"}
    touch(conv)
    base = st.get("base")
    answer, cmds, t0 = last_turn(event.get("transcriptPath"))
    since = t0 or st.get("turn_start") or st.get("start", time.time())
    figs, docs = recent_files(base, since)
    touched = {}
    for p in figs + docs:
        kind = "figures" if p.endswith(".png") else os.path.basename(os.path.dirname(p))
        touched.setdefault(project_id_from(p, base), set()).add(kind)
    focus = project_of(st.get("workspace") or [], base)
    projects = list(touched) + ([focus] if focus and focus not in touched else [])
    said = answer + "\n" + "\n".join(cmds)
    for pid in sorted(st.get("projects") or [], key=len, reverse=True):   # 回答或命令里点名的项目
        if pid not in projects and re.search(r"(?<![\w/-])" + re.escape(pid) + r"(?![\w-])", said):
            projects.append(pid)
    if not projects or not (answer or touched):
        return {"decision": "stop"}
    problems, summary = [], []
    t_start = time.time()
    for proj in projects[:3]:
        if time.time() - t_start > REVIEW_BUDGET:
            break
        res = run_review(proj, answer, cmds, since, touched.get(proj, set()))
        if not res:
            continue
        c = res.get("counts") or {}
        summary.append(f"{proj}：必须修 {c.get('block', 0)}、提醒 {c.get('warn', 0)}")
        problems += [(proj, i) for i in turn_problems(res, touched.get(proj, set()))]
    st["last_review"] = {"time": time.time(), "summary": summary}
    import hashlib
    turn_key = hashlib.sha1((event.get("lastUserInput") or "").encode("utf-8")).hexdigest()[:12] + ":" + str(int(since))
    if not problems or event.get("continuationActive") or st.get("nudged_turn") == turn_key:
        save_state(conv, st)
        return {"decision": "stop"}
    st["nudged_turn"] = turn_key
    save_state(conv, st)
    lines = [f"- [{proj}] {i.get('msg')}" + (f" → {i['fix']}" if i.get("fix") else "") for proj, i in problems[:12]]
    reason = ("【BioFlow 审稿】插件刚对你这一轮的回答和产出跑了 `bioflow review`（对账 + 各项检查），"
              "有必须修的问题：\n" + "\n".join(lines)
              + "\n请逐条处理：能修就修好；回答里说错的（数字、方向、说跑了其实没跑、文件或引用不存在）要向用户更正；"
                "修不了的如实告诉用户。绝不为了过检查改数值、阈值或顺序。完整结果在驾驶舱「审稿」卡片和 "
                "results/review/latest.json。")
    return {"decision": "continue", "reason": reason}


# ---------------------------------------------------------------- 入口
HANDLERS = {"session-start": session_start, "pre-tool": pre_tool, "stop": stop}
DEFAULTS = {"session-start": {}, "pre-tool": {"decision": "allow"}, "stop": {"decision": "stop"}}


def main():
    pu.ensure_utf8_stdio()
    which = sys.argv[1] if len(sys.argv) > 1 else ""
    try:
        event = json.load(sys.stdin)
        out = HANDLERS[which](event)
    except Exception:  # noqa: BLE001  钩子出错绝不卡住引擎
        out = DEFAULTS.get(which, {})
    print(json.dumps(out, ensure_ascii=False))


if __name__ == "__main__":
    main()
