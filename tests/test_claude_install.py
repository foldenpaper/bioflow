import json
import os
import subprocess
import sys
import time

from bioflow import __version__, claude_install as ci


def hook(script, which, event, state):
    env = {**os.environ, "BIOFLOW_AGENT_STATE": str(state), "BIOFLOW_AGENT_HOME": str(state / "home"),
           "BIOFLOW_DIR": str(ci.ROOT), "PYTHONUTF8": "1"}
    env.pop("BIOFLOW_PROJECTS", None)
    r = subprocess.run([sys.executable, str(script), which], input=json.dumps(event), capture_output=True,
                       text=True, encoding="utf-8", env=env, timeout=120)
    assert r.returncode == 0, r.stderr
    return json.loads(r.stdout) if r.stdout.strip() else None


def built(tmp_path, **kw):
    dest = tmp_path / "market"
    skills = ci.build(dest, **kw)
    return dest / "plugins" / "bioflow", skills


def test_build(tmp_path):
    plug, skills = built(tmp_path)
    built(tmp_path)  # again: replaces
    assert json.loads((plug / ".claude-plugin" / "plugin.json").read_text(encoding="utf-8"))["version"] == __version__
    assert {"workbench", "figures", "bioflow-workflow"} <= set(skills)
    assert all((plug / "skills" / s / "SKILL.md").exists() for s in skills)
    assert (plug / "bioflow_dir.txt").read_text(encoding="utf-8").strip() == str(ci.ROOT)


def test_build_windows(tmp_path):
    plug, _ = built(tmp_path, platform="nt")
    assert "python3 " not in (plug / "hooks" / "hooks.json").read_text(encoding="utf-8")
    assert json.loads((plug / ".mcp.json").read_text(encoding="utf-8"))["mcpServers"]["bioflow"]["command"] != "python3"


def test_mcp_lists_no_view_tools(tmp_path):
    plug, _ = built(tmp_path)
    srv = json.loads((plug / ".mcp.json").read_text(encoding="utf-8"))["mcpServers"]["bioflow"]
    out = subprocess.run([sys.executable, str(plug / "scripts" / "bioflow_mcp.py")],
                         input='{"jsonrpc":"2.0","id":1,"method":"tools/list"}\n', capture_output=True, text=True,
                         encoding="utf-8", env={**os.environ, **srv["env"]}, timeout=60).stdout
    tools = json.loads(out)["result"]["tools"]
    assert {t["name"] for t in tools} == {"status", "decide", "review", "cards", "propose_lesson", "add_todo", "open_notebook"}
    assert not any("_meta" in t for t in tools)


def test_pre_tool(tmp_path):
    plug, _ = built(tmp_path)
    script, repo = plug / "scripts" / "claude_hooks.py", str(ci.ROOT)

    def decide(tool, cwd=repo, **inp):
        r = hook(script, "pre-tool", {"session_id": "s", "cwd": cwd, "tool_name": tool, "tool_input": inp}, tmp_path)
        return r and r["hookSpecificOutput"]["permissionDecision"]

    assert decide("Bash", command="git push origin x") == "ask"
    assert decide("Bash", command="python -m bioflow colab run s a.py --transfer upload") == "deny"
    assert decide("Bash", command="python -m bioflow status") is None   # never "allow": normal permissions apply
    assert decide("Edit", file_path="style.json") == "ask"
    assert decide("Write", file_path=repo + "/docs/x.md") is None
    assert decide("mcp__plugin_bioflow_bioflow__add_todo", project="p", text="t") == "ask"
    # other projects are left alone, unless the command itself points at BioFlow
    other = str(tmp_path)
    assert decide("Bash", cwd=other, command="git push") is None
    assert decide("Edit", cwd=other, file_path="style.json") is None
    assert decide("Bash", cwd=other, command=f"cd {repo} && git push") == "ask"


def test_start_and_stop_ignore_other_projects(tmp_path):
    plug, _ = built(tmp_path)
    script = plug / "scripts" / "claude_hooks.py"
    ev = {"session_id": "s", "cwd": str(tmp_path), "transcript_path": str(tmp_path / "none.jsonl")}
    assert hook(script, "session-start", ev, tmp_path) is None
    assert hook(script, "stop", ev, tmp_path) is None
    assert not (tmp_path / "s.json").exists()


def test_stop_reads_claude_transcript(tmp_path, monkeypatch):
    monkeypatch.setenv("BIOFLOW_AGENT_STATE", str(tmp_path))
    monkeypatch.syspath_prepend(str(ci.SRC / "scripts"))
    monkeypatch.syspath_prepend(str(ci.PLUGIN_SRC / "scripts"))
    for m in ("claude_hooks", "bioflow_hooks"):
        sys.modules.pop(m, None)
    import claude_hooks as ch

    ts = "2026-12-22T01:00:00.000Z"
    rows = [
        {"type": "user", "timestamp": "2026-12-22T00:00:00.000Z", "message": {"content": "old"}},
        {"type": "assistant", "message": {"content": [{"type": "tool_use", "input": {"command": "old cmd"}}]}},
        {"type": "user", "timestamp": ts, "message": {"content": [{"type": "text", "text": "run demo"}]}},
        {"type": "assistant", "message": {"content": [{"type": "tool_use", "input": {"command": "new cmd"}}]}},
        {"type": "user", "message": {"content": [{"type": "tool_result", "content": "ok"}]}},
        {"type": "user", "isMeta": True, "message": {"content": "reminder"}},
        {"type": "assistant", "message": {"content": [{"type": "text", "text": "demo 有 5 个基因"}]}},
        {"type": "assistant", "isSidechain": True, "message": {"content": [{"type": "text", "text": "subagent"}]}},
    ]
    t = tmp_path / "t.jsonl"
    t.write_text("\n".join(json.dumps(r) for r in rows), encoding="utf-8")
    assert ch.last_turn(str(t)) == ("demo 有 5 个基因", ["new cmd"], ch.bh._iso_ts(ts))

    base = tmp_path / "bioflow_projects"
    (base / "demo").mkdir(parents=True)
    (tmp_path / "s.json").write_text(json.dumps({"start": time.time(), "base": str(base), "workspace": [str(base / "demo")]}))
    seen = {}

    def review(proj, answer, cmds, since, kinds=()):
        seen.update(proj=proj, answer=answer, cmds=cmds)
        return {"counts": {"block": 1}, "items": [{"level": "block", "section": "claims", "msg": "数字对不上"}]}

    monkeypatch.setattr(ch.bh, "run_review", review)
    monkeypatch.setattr(ch.bh, "last_turn", ch.bh.last_turn)   # stop() replaces it; restore for other tests
    ev = {"session_id": "s", "cwd": str(base / "demo"), "transcript_path": str(t)}
    out = ch.stop(ev)
    assert out["decision"] == "block" and "数字对不上" in out["reason"] and "驾驶舱" not in out["reason"]
    assert seen == {"proj": "demo", "answer": "demo 有 5 个基因", "cmds": ["new cmd"]}
    assert ch.stop({**ev, "stop_hook_active": True}) is None   # one follow-up per turn
