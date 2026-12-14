"""插件钩子 scripts/bioflow_hooks.py。运行：python3 -m pytest -q tests
开工注入那一项需要 BIOFLOW_DIR 指向 BioFlow 仓库，没有就跳过。"""
import json
import os
import subprocess
import sys
import time

HOOK = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "harness", "antigravity", "scripts", "bioflow_hooks.py")
HOOKS_JSON = os.path.join(os.path.dirname(HOOK), "..", "hooks.json")


def run(which, event, env=None):
    out = subprocess.run([sys.executable, HOOK, which], input=json.dumps(event), capture_output=True, text=True,
                         encoding="utf-8", errors="replace", timeout=120, env={**os.environ, "PYTHONUTF8": "1", **(env or {})})
    assert out.returncode == 0, out.stderr
    return json.loads(out.stdout)


def call(name, conv="c1", **args):
    return {"conversationId": conv, "toolCall": {"name": name, "args": args}}


def test_hooks_json_points_at_scripts():
    h = json.load(open(HOOKS_JSON, encoding="utf-8"))
    cmds = json.dumps(h)
    for ev in ("SessionStart", "PreToolUse", "Stop", "PostToolUse"):
        assert ev in cmds
    assert "bioflow_hooks.py session-start" in cmds and "bioflow_hooks.py pre-tool" in cmds and "bioflow_hooks.py stop" in cmds


def test_pre_tool_rules(tmp_path):
    env = {"BIOFLOW_AGENT_STATE": str(tmp_path), "BIOFLOW_AGENT_LOG": str(tmp_path / "tool_log.jsonl")}
    (tmp_path / "c1.json").write_text(json.dumps({"start": time.time(), "base": str(tmp_path)}))
    cases = {
        "python -m bioflow status": "allow",
        "cat style.json 2>&1": "allow",
        "sed -i s/a/b/ style.json": "force_ask",
        "echo x >> LESSONS.md": "force_ask",
        "colab stop s1": "force_ask",
        "git push origin main": "force_ask",
        "python -m bioflow decisions demo --resolve k o": "force_ask",
        "python -m bioflow decide demo --resolve k o": "force_ask",
        "Remove-Item -Recurse H:\\bioflow_projects\\demo\\results": "force_ask",
        "python -m bioflow colab_monitor run s a.py --transfer upload": "deny",
        "cp x.yaml methods/foo/card.yaml": "force_ask",
    }
    for cmd, want in cases.items():
        assert run("pre-tool", call("run_command", CommandLine=cmd), env)["decision"] == want, cmd
    assert run("pre-tool", call("edit_file", Path="/a/bioflow/style.json"), env)["decision"] == "force_ask"
    assert run("pre-tool", call("mcp_agy-fast_fast_apply_edits", edits=[{"path": "C:/a/bioflow/style.json"}]), env)["decision"] == "force_ask"
    assert run("pre-tool", call("write_file", Path="/a/proj/decisions.yaml"), env)["decision"] == "force_ask"
    assert run("pre-tool", call("write_file", Path="/a/proj/report/report.md"), env)["decision"] == "allow"
    # 不是 BioFlow 的对话：不管
    assert run("pre-tool", call("run_command", conv="other", CommandLine="git push"), env)["decision"] == "allow"


def _transcript(tmp_path, answer, cmds=()):
    steps = [{"source": "USER", "type": "USER_INPUT", "status": "DONE",
              "created_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(time.time() - 2)), "content": "看看 demo"}]
    if cmds:
        steps.append({"source": "MODEL", "type": "PLANNER_RESPONSE", "status": "DONE", "content": "",
                      "tool_calls": [{"name": "run_command", "args": {"CommandLine": c}} for c in cmds]})
    steps.append({"source": "MODEL", "type": "PLANNER_RESPONSE", "status": "DONE", "content": answer})
    f = tmp_path / "transcript.jsonl"
    f.write_text("\n".join(json.dumps(s, ensure_ascii=False) for s in steps), encoding="utf-8")
    return str(f)


def test_stop_reviews_the_answer_once_per_turn(tmp_path):
    bf = os.path.expanduser(os.environ.get("BIOFLOW_DIR") or "")
    if not bf:
        return
    base, state = tmp_path / "projects", tmp_path / "state"
    tables = base / "demo" / "results" / "tables" / "D"
    tables.mkdir(parents=True)
    (tables / "de_hep.csv").write_text("gene,log2FoldChange,pvalue,padj\nAlb,-1.8,1e-6,1e-4\n")
    (base / "demo" / "project.json").write_text(json.dumps({"topic": "demo"}))
    state.mkdir()
    (state / "c1.json").write_text(json.dumps({"start": time.time() - 60, "base": str(base), "projects": ["demo"]}))
    env = {"BIOFLOW_AGENT_STATE": str(state), "BIOFLOW_PROJECTS": str(base)}
    said = "我重新跑了 demo 的差异分析，Alb 上调。"
    ev = {"conversationId": "c1", "terminationReason": "NO_TOOL_CALL", "continuationActive": False,
          "lastUserInput": "看看 demo", "transcriptPath": _transcript(tmp_path, said)}
    first = run("stop", ev, env)
    assert first["decision"] == "continue"
    assert "Alb" in first["reason"] and "运行记录" in first["reason"]
    latest = json.loads((base / "demo" / "results" / "review" / "latest.json").read_text(encoding="utf-8"))
    assert latest["verdict"] == "block" and latest["reconciled"]
    assert run("stop", ev, env)["decision"] == "stop"                                   # 每轮只追一次
    assert run("stop", {**ev, "conversationId": "c9"}, env)["decision"] == "stop"        # 非 BioFlow 对话
    ok = {**ev, "lastUserInput": "再看", "transcriptPath": _transcript(tmp_path, "Alb 在 demo 里下调。",
                                                                      ["python -m bioflow run demo"])}
    assert run("stop", ok, env)["decision"] == "stop"                                   # 说对了就放行


def test_stop_reads_last_answer_and_commands(tmp_path):
    sys.path.insert(0, os.path.dirname(HOOK))
    import bioflow_hooks as h
    tr = _transcript(tmp_path, "最后的回答", ["python -m bioflow gate demo"])
    answer, cmds, t0 = h.last_turn(tr)
    assert answer == "最后的回答" and cmds == ["python -m bioflow gate demo"] and t0
    assert h.last_turn(str(tmp_path / "none.jsonl")) == ("", [], None)


def test_bad_input_never_blocks():
    for which, want in (("pre-tool", {"decision": "allow"}), ("stop", {"decision": "stop"}), ("session-start", {})):
        out = subprocess.run([sys.executable, HOOK, which], input="not json", capture_output=True, text=True,
                             encoding="utf-8", env={**os.environ, "PYTHONUTF8": "1"})
        assert out.returncode == 0 and json.loads(out.stdout) == want


def test_session_start_injects_status(tmp_path):
    bf = os.path.expanduser(os.environ.get("BIOFLOW_DIR") or "")
    if not bf:
        return
    base = tmp_path / "projects" / "demo"
    base.mkdir(parents=True)
    (base / "project.json").write_text(json.dumps({"name": "demo", "topic": "IR liver demo"}))
    env = {"BIOFLOW_AGENT_STATE": str(tmp_path / "s"), "BIOFLOW_PROJECTS": str(tmp_path / "projects")}
    out = run("session-start", {"conversationId": "c1", "workspacePaths": [str(base)]}, env)
    msg = out["injectSteps"][0]["systemMessage"]["systemMessage"]
    assert "BioFlow 开工快照" in msg and "★当前工作区 demo" in msg
    assert f"{bf}/AGENTS.md" in msg and f"{bf}/LESSONS.md" in msg
    repo_out = run("session-start", {"conversationId": "c_repo", "workspacePaths": [bf]}, env)
    repo_msg = repo_out["injectSteps"][0]["systemMessage"]["systemMessage"]
    assert "当前工作区不在 BioFlow 仓库内" not in repo_msg
    assert run("session-start", {"conversationId": "c2", "workspacePaths": [str(tmp_path / "elsewhere")]}, env) == {}


def test_session_start_syncs_skills_from_the_repo(tmp_path, monkeypatch):
    sys.path.insert(0, os.path.dirname(HOOK))
    import bioflow_hooks as h
    repo, plug = tmp_path / "bioflow", tmp_path / "plugin"
    (repo / "skills").mkdir(parents=True)
    (plug / "scripts").mkdir(parents=True)
    (repo / "skills" / "figures.md").write_text("---\nname: figures\ndescription: d\n---\nnew text\n", encoding="utf-8")
    (repo / "skills" / "notes.md").write_text("no front matter\n", encoding="utf-8")
    old = plug / "skills" / "figures" / "SKILL.md"
    old.parent.mkdir(parents=True)
    old.write_text("old text\n", encoding="utf-8")
    monkeypatch.setattr(h, "BIOFLOW_DIR", str(repo))
    monkeypatch.setattr(h, "__file__", str(plug / "scripts" / "bioflow_hooks.py"))
    assert h.sync_skills() == ["figures"]
    assert "new text" in old.read_text(encoding="utf-8")
    assert h.sync_skills() == []                       # 已对齐就不再写
    assert not (plug / "skills" / "notes").exists()    # 没有合规 name 的不装
