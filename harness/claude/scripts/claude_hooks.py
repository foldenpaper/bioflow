#!/usr/bin/env python3
# Claude Code 钩子适配层：规则和审稿逻辑都在 bioflow_hooks.py（与 Antigravity 共用），这里只翻译两边的格式。
# 任何意外都不输出、退出码 0（= 交回 Claude 的正常流程），绝不卡住对话。
# 状态写到 ~/.claude/bioflow/sessions，不和 Antigravity 的混在一起：它的投递助手会按那个目录找对话。
import json
import os
import re
import sys
import time

os.environ.setdefault("BIOFLOW_AGENT_STATE", "~/.claude/bioflow/sessions")
HERE = os.path.dirname(os.path.abspath(__file__))
# 安装后两份脚本在同一目录；在仓库里直接运行时用 harness/antigravity/scripts
for _p in (os.path.join(HERE, "..", "..", "antigravity", "scripts"), HERE):
    if os.path.exists(os.path.join(_p, "bioflow_hooks.py")):
        sys.path.insert(0, _p)
import bioflow_hooks as bh  # noqa: E402

pu = bh.pu
WRITE_TOOLS = ("propose_lesson", "add_todo")


def _entries(path):
    try:
        with open(path, encoding="utf-8", errors="replace") as f:
            for line in f:
                try:
                    e = json.loads(line)
                except ValueError:
                    continue
                if isinstance(e, dict) and not e.get("isSidechain"):
                    yield e
    except OSError:
        return


def _blocks(entry):
    content = (entry.get("message") or {}).get("content")
    if isinstance(content, str):
        return [{"type": "text", "text": content}]
    return [b for b in content or [] if isinstance(b, dict)]


def last_turn(path):
    """Claude 的 transcript：最后一次用户输入之后的 (最后一条回答, 执行过的命令, 开始时间)。"""
    answer, cmds, t0 = "", [], None
    for e in _entries(path or ""):
        blocks = _blocks(e)
        if e.get("type") == "user":
            is_result = any(b.get("type") == "tool_result" for b in blocks)
            if not e.get("isMeta") and not is_result:
                answer, cmds, t0 = "", [], bh._iso_ts(e.get("timestamp"))
        elif e.get("type") == "assistant":
            text = "\n".join(b.get("text") or "" for b in blocks if b.get("type") == "text").strip()
            answer = text or answer
            cmds += [str(b["input"]["command"]) for b in blocks
                     if b.get("type") == "tool_use" and (b.get("input") or {}).get("command")]
    return answer, cmds, t0


def in_workspace(event):
    cwd = event.get("cwd") or ""
    return bool(cwd) and bh.is_bioflow_workspace([cwd], pu.guess_projects_bases())


def session_start(event):
    out = bh.session_start({"conversationId": event.get("session_id"), "cwd": event.get("cwd")})
    steps = out.get("injectSteps") or []
    if not steps:
        return None
    msg = steps[0]["systemMessage"]["systemMessage"]
    # Claude 里没有驾驶舱侧栏
    msg = "\n".join(line for line in msg.split("\n") if "驾驶舱" not in line)
    msg += "\n在这里处理 BioFlow 课题前，先用 bioflow:workbench 技能（插件的用法和 Claude 里的差别）。"
    return {"hookSpecificOutput": {"hookEventName": "SessionStart", "additionalContext": msg}}


def _call(event):
    """Claude 的工具调用 -> bioflow_hooks.check_tool 认识的 (名字, 参数)。"""
    args = event.get("tool_input") or {}
    if event.get("tool_name") == "Bash":
        return "run_command", {"CommandLine": args.get("command") or ""}
    path = str(args.get("file_path") or args.get("notebook_path") or "")
    if path and not os.path.isabs(path):
        path = os.path.join(event.get("cwd") or "", path)
    return "edit_file", {"Path": path}


def _concerns_bioflow(event, name, args):
    """开工钩子记过的对话、当前目录在 BioFlow 里，或者这条命令/文件本身指向 BioFlow。"""
    if bh.load_state(event.get("session_id")) or in_workspace(event):
        return True
    if name == "run_command":
        cmd = args["CommandLine"]
        return bh.BIOFLOW_DIR in cmd or bool(re.search(r"code/bioflow\b|bioflow_projects|-m\s+bioflow\b", cmd))
    return bh.under(args["Path"], bh.BIOFLOW_DIR) or any(bh.under(args["Path"], b) for b in pu.guess_projects_bases())


def pre_tool(event):
    tool = str(event.get("tool_name") or "")
    if tool.startswith("mcp__") and tool.rsplit("__", 1)[-1] in WRITE_TOOLS:
        hit = ("force_ask", "这个 BioFlow 工具会写文件，先请用户确认。")
    else:
        name, args = _call(event)
        hit = bh.check_tool(name, args) if _concerns_bioflow(event, name, args) else None
    if not hit:
        return None   # 不回答 allow：那会跳过 Claude 自己的权限检查
    return {"hookSpecificOutput": {"hookEventName": "PreToolUse",
                                   "permissionDecision": "deny" if hit[0] == "deny" else "ask",
                                   "permissionDecisionReason": hit[1]}}


def stop(event):
    sid = event.get("session_id")
    if not bh.load_state(sid):
        # 对话中途才切进 BioFlow 目录：开工钩子没认出来，这里补记
        if not in_workspace(event):
            return None
        base = pu.load_config().get("projects_base") or next(iter(pu.guess_projects_bases()), None)
        bh.save_state(sid, {"start": time.time(), "base": base, "workspace": [event["cwd"]], "projects": []})

    def turn(path):
        answer, cmds, t0 = last_turn(path)
        return event.get("last_assistant_message") or answer, cmds, t0

    bh.last_turn = turn
    out = bh.stop({"conversationId": sid, "transcriptPath": event.get("transcript_path"),
                   "continuationActive": bool(event.get("stop_hook_active"))})
    if out.get("decision") != "continue":
        return None
    return {"decision": "block", "reason": out["reason"].replace("驾驶舱「审稿」卡片和 ", "项目的 ")}


HANDLERS = {"session-start": session_start, "pre-tool": pre_tool, "stop": stop}


def main():
    pu.ensure_utf8_stdio()
    try:
        out = HANDLERS[sys.argv[1]](json.load(sys.stdin))
    except Exception:  # noqa: BLE001  钩子出错绝不卡住对话
        out = None
    if out:
        print(json.dumps(out, ensure_ascii=False))


if __name__ == "__main__":
    main()
