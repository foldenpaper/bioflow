# scripts/log_tool.py —— 插件里的"行车记录仪"钩子（hooks.json 里注册）
# Antigravity 每用完一次工具（PostToolUse），就把这次调用的信息通过 stdin 交给本脚本。
# 本脚本把它记成 tool_log.jsonl 里的一行，然后回答 {}（表示"我看过了，继续"）。
# bioflow_hooks.py pre-tool 在每条 run_command 开始前调 log_line(event, "start") 再记一行 phase=start
# （只挂一个 PreToolUse 钩子，免得两个钩子的决定互相打架），
# 这样文件查看器的「出处」能按时间把一次 BioFlow 运行对上「哪个对话、哪条命令」做的。
# 无论出什么错都只回答 {}，绝不卡住引擎。
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import platform_util as pu  # noqa: E402

# 插件装好后所在目录是只读的，所以日志写到 ~/.gemini/bioflow/ 下（可用 BIOFLOW_AGENT_LOG 改）
LOG = os.path.expanduser(os.environ.get("BIOFLOW_AGENT_LOG", "~/.gemini/bioflow/tool_log.jsonl"))


def short_args(name, args):
    """只挑最有用的一项：命令行、文件路径或搜索词，太长就截断。"""
    for key in ("CommandLine", "Path", "query", "ToolName", "Uri"):
        if key in args:
            text = str(args[key])
            return text if len(text) <= 300 else text[:300] + "…"
    return json.dumps(args, ensure_ascii=False)[:300]


FULL_KEYS = ("CommandLine", "Path", "TargetFile", "AbsolutePath")


def full_args(args):
    """出处要用的完整命令或文件路径（最多 2000 字）。"""
    for key in FULL_KEYS:
        if args.get(key):
            return key, str(args[key])[:2000]
    return None, None


def log_line(event, phase="end"):
    try:
        call = event.get("toolCall") or {}
        args = call.get("args") or {}
        key, full = full_args(args)
        line = {
            "time": time.strftime("%Y-%m-%d %H:%M:%S"),
            "t": round(time.time(), 2),
            "phase": "start" if phase == "start" else "end",
            "conversation_id": event.get("conversationId"),
            "step": event.get("stepIdx"),
            "tool": call.get("name"),
            "what": short_args(call.get("name"), call.get("args") or {}),
            "error": event.get("error") or "",
            "cwd": event.get("cwd"),
            "transcript": event.get("transcriptPath"),
        }
        if key == "CommandLine":
            line["command"] = full
        elif full:
            line["path"] = full
        if phase == "start":
            line.pop("error")
        os.makedirs(os.path.dirname(LOG), exist_ok=True)
        with open(LOG, "a", encoding="utf-8") as f:
            f.write(json.dumps(line, ensure_ascii=False) + "\n")
    except Exception:
        pass


def main():
    pu.ensure_utf8_stdio()
    try:
        log_line(json.load(sys.stdin), "end")
    except Exception:
        pass
    print("{}")


if __name__ == "__main__":
    main()
