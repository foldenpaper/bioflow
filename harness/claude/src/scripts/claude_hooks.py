#!/usr/bin/env python3
# scripts/claude_hooks.py —— Claude Code 钩子的薄适配层，只用 Python 标准库。
#
# 规则逻辑只有一份：harness/antigravity/scripts/bioflow_hooks.py（构建时复制到本目录）。
# 这里只把 Claude Code 的事件格式翻译过去、把回答翻译回来：
#   session-start  SessionStart：跑 `bioflow status --json`，把【BioFlow 开工快照】作为 additionalContext 注入。
#   pre-tool       PreToolUse：Bash / Write / Edit / MultiEdit / NotebookEdit 按 BioFlow 硬规则检查，
#                  force_ask → ask（弹确认），deny → deny。
# 约定（Claude Code hooks 文档）：事件 JSON 从 stdin 进来，回答 JSON 打到 stdout，退出码 0。
# 任何意外都不输出任何决定（交回正常权限流程），绝不卡住 Claude Code。
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
# 状态与配置放在 ~/.claude/bioflow/，和 Antigravity 的 ~/.gemini/bioflow/ 分开
os.environ.setdefault("BIOFLOW_AGENT_HOME", os.path.expanduser("~/.claude/bioflow"))
os.environ.setdefault("BIOFLOW_AGENT_STATE", os.path.join(os.environ["BIOFLOW_AGENT_HOME"], "sessions"))
sys.path.insert(0, HERE)

# 只有 Antigravity 驾驶舱才有意义的提示行，在 Claude Code 里去掉
_AGY_ONLY = ("开始回答前先调用一次 BioFlow 的 `notebook` 工具",)

EDIT_TOOLS = ("Write", "Edit", "MultiEdit", "NotebookEdit")


def session_start(event, bh):
    res = bh.session_start({"conversationId": event.get("session_id"), "cwd": event.get("cwd") or os.getcwd()})
    steps = (res or {}).get("injectSteps") or []
    if not steps:
        return {}
    msg = steps[0].get("systemMessage", {}).get("systemMessage", "")
    msg = "\n".join(line for line in msg.splitlines() if not line.startswith(_AGY_ONLY))
    if not msg.strip():
        return {}
    return {"hookSpecificOutput": {"hookEventName": "SessionStart", "additionalContext": msg}}


def translate(tool, args):
    """Claude Code 的工具调用 → bioflow_hooks.check_tool 认得的 (名字, 参数)。"""
    if tool == "Bash":
        return "run_command", {"CommandLine": args.get("command") or ""}
    if tool in EDIT_TOOLS:
        return "write_file", {"Path": args.get("file_path") or args.get("notebook_path") or ""}
    return None, None


def pre_tool(event, bh):
    name, args = translate(event.get("tool_name") or "", event.get("tool_input") or {})
    if not name:
        return {}
    in_session = bool(bh.load_state(event.get("session_id")))
    touches_repo = bool(args.get("Path")) and bh.under(args["Path"], bh.BIOFLOW_DIR)
    if not in_session and not touches_repo:
        return {}
    hit = bh.check_tool(name, args)
    if not hit:
        return {}
    decision, reason = hit
    return {"hookSpecificOutput": {"hookEventName": "PreToolUse",
                                   "permissionDecision": "deny" if decision == "deny" else "ask",
                                   "permissionDecisionReason": reason}}


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    out = {}
    try:
        import platform_util as pu
        pu.ensure_utf8_stdio()
        event = json.loads(sys.stdin.read() or "{}")
        import bioflow_hooks as bh
        if mode == "session-start":
            out = session_start(event, bh)
        elif mode == "pre-tool":
            out = pre_tool(event, bh)
    except Exception:  # noqa: BLE001 —— 钩子绝不能让 Claude Code 卡住
        out = {}
    sys.stdout.write(json.dumps(out, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
