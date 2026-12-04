#!/usr/bin/env python3
"""A stand-in for the Antigravity CLI (agy) in tests. It prints stream-json lines shaped like the
documented headless output (init, step_update, result). FAKE_AGY_MODE picks a scenario:
ok (default), auth (not signed in), approval (a write tool soft-denied), slow (waits to be stopped).
Every call's argv, cwd and a few env vars go to $FAKE_AGY_LOG as one JSON line."""
import json
import os
import sys
import time

if "--version" in sys.argv:
    print("agy 9.9.9 (fake)")
    sys.exit(0)
mode = os.environ.get("FAKE_AGY_MODE", "ok")
if os.environ.get("FAKE_AGY_LOG"):
    with open(os.environ["FAKE_AGY_LOG"], "a", encoding="utf-8") as f:
        f.write(json.dumps({"argv": sys.argv[1:], "cwd": os.getcwd(),
                            "has_key": "GEMINI_API_KEY" in os.environ,
                            "projects": os.environ.get("BIOFLOW_PROJECTS")}) + "\n")
argv = sys.argv[1:]
conv = argv[argv.index("--conversation") + 1] if "--conversation" in argv else "conv-0001"


def emit(obj):
    print(json.dumps(obj), flush=True)


if mode == "auth":
    print("Error: authentication required. Run `agy` interactively to sign in.", file=sys.stderr)
    emit({"event": "result", "result": {"conversation_id": "", "status": "ERROR",
                                        "error": "authentication required", "response": ""}})
    sys.exit(1)
emit({"event": "init", "conversation_id": conv, "init": {"cwd": os.getcwd(), "tools": ["run_command"],
                                                          "permission_mode": "request-review"}})
su = lambda **k: emit({"event": "step_update", "step_update": {"conversation_id": conv, **k}})
su(step_index=0, state="DONE", step_type="user_input")
su(step_index=1, state="ACTIVE", step_type="tool", tool_name="status",
   tool_info={"name": "status", "parameters": {"project": "demo"}})
su(step_index=1, state="DONE", step_type="tool", tool_name="status",
   tool_info={"name": "status", "parameters": {"project": "demo"}, "output": "1 project, 0 unread edits"})
if mode == "approval":
    su(step_index=2, state="DONE", step_type="tool", tool_name="add_todo",
       tool_info={"name": "add_todo", "parameters": {"text": "x"},
                  "error": {"type": "PERMISSION_DENIED", "message": "needs approval"}})
    print("Tool add_todo requires approval and was soft-denied in headless mode. "
          "Add mcp(bioflow_cli/add_todo) to permissions.allow to allow it.", file=sys.stderr, flush=True)
if mode == "slow":
    su(step_index=3, state="ACTIVE", step_type="agent_response", text_delta="正在")
    time.sleep(30)
su(step_index=3, state="ACTIVE", step_type="agent_response", text_delta="结论：")
su(step_index=3, state="ACTIVE", step_type="agent_response", text_delta="一切正常。")
su(step_index=3, state="DONE", step_type="agent_response", text_delta="结论：一切正常。")
emit({"event": "result", "result": {"conversation_id": conv, "status": "SUCCESS",
                                    "response": "结论：一切正常。", "duration_seconds": 0.1, "num_turns": 1}})
