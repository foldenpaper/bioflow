"""文件查看器「出处」：工具日志按时间和脚本名对上对话，transcript 里取出那一轮；真 BioFlow 环境下端到端。
运行：python3 -m pytest -q tests/test_origin_view.py（端到端那项要 BIOFLOW_DIR 指向带 bioflow.origin 的 BioFlow 仓库）。"""
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.join(HERE, "..", "..", "harness", "antigravity", "scripts")
SERVER = os.path.join(SCRIPTS, "bioflow_mcp.py")
sys.path.insert(0, SCRIPTS)
import origin_data  # noqa: E402


def write_transcript(path, command):
    steps = [
        {"type": "USER_INPUT", "source": "USER_EXPLICIT", "content": "先做别的", "created_at": "2026-12-05T01:00:00Z"},
        {"type": "PLANNER_RESPONSE", "content": "好的", "tool_calls": [{"name": "run_command", "args": {"CommandLine": "ls"}}]},
        {"type": "USER_INPUT", "source": "USER_EXPLICIT", "content": "把火山图画出来", "created_at": "2026-12-05T02:00:00Z"},
        {"type": "PLANNER_RESPONSE", "content": "", "tool_calls": [{"name": "run_command", "args": {"CommandLine": command}}]},
        {"type": "PLANNER_RESPONSE", "content": "画好了，Figure01.png 检查通过。"},
        {"type": "USER_INPUT", "source": "USER_EXPLICIT", "content": "下一件事"},
        {"type": "PLANNER_RESPONSE", "content": "别的回答"},
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(json.dumps(s, ensure_ascii=False) + "\n" for s in steps), encoding="utf-8")


def test_match_and_turn(tmp_path):
    tr = tmp_path / "conv-a" / "transcript.jsonl"
    cmd = "cd ~/code/bioflow && .venv/bin/python projects/demo/scripts/volcano.py"
    write_transcript(tr, cmd)
    t0 = 1_800_000_000.0
    log = [
        {"t": t0 - 30, "_t": t0 - 30, "phase": "start", "tool": "run_command", "conversation_id": "conv-b", "command": "ls -la"},
        {"t": t0 - 5, "_t": t0 - 5, "phase": "start", "tool": "run_command", "conversation_id": "conv-a",
         "command": cmd, "transcript": str(tr)},
        {"t": t0 + 1, "_t": t0 + 1, "phase": "start", "tool": "run_command", "conversation_id": "conv-c", "command": "git status"},
    ]
    o = {"project": "demo", "runs": [{"id": "r1", "t_start": t0, "t_end": t0 + 60}],
         "code": {"argv": ["projects/demo/scripts/volcano.py"], "script": {"path": "/x/volcano.py"}}}
    m = origin_data.match_conversation(o, "/p/Figure01.png", log)
    assert m["entry"]["conversation_id"] == "conv-a" and m["how"] == "time"     # 脚本名对上，比时间更近的 git status 赢不了
    t = origin_data.turn_of(origin_data.load_steps(str(tr)), command=cmd)
    assert t["user"] == "把火山图画出来" and t["answer"].startswith("画好了")
    assert [c["this"] for c in t["commands"]] == [True]
    assert origin_data.transcript_of("conv-a", log) == str(tr)


def test_nothing_near_the_run():
    o = {"runs": [{"id": "r1", "t_start": 1_800_000_000.0}], "code": {}}
    log = [{"_t": 1_700_000_000.0, "tool": "run_command", "conversation_id": "x", "command": "python a.py"}]
    assert origin_data.match_conversation(o, "/p/f.png", log) is None


def test_old_log_lines_use_local_time():
    e = {"time": time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(1_800_000_000))}
    assert abs(origin_data.entry_time(e) - 1_800_000_000) < 1


def test_start_line_from_pre_tool(tmp_path):
    log = tmp_path / "tool_log.jsonl"
    ev = {"conversationId": "c1", "transcriptPath": "/t.jsonl",
          "toolCall": {"name": "run_command", "args": {"CommandLine": "python x.py " + "a" * 3000}}}
    env = {**os.environ, "BIOFLOW_AGENT_LOG": str(log), "BIOFLOW_AGENT_STATE": str(tmp_path / "s"), "PYTHONUTF8": "1"}
    out = subprocess.run([sys.executable, os.path.join(SCRIPTS, "bioflow_hooks.py"), "pre-tool"],
                         input=json.dumps(ev), capture_output=True, text=True, encoding="utf-8", env=env, timeout=30)
    assert json.loads(out.stdout)["decision"] == "allow"
    e = json.loads(log.read_text(encoding="utf-8").splitlines()[0])
    assert e["phase"] == "start" and e["transcript"] == "/t.jsonl" and len(e["command"]) == 2000 and e["t"] > 0


def test_origin_end_to_end(tmp_path):
    bf = os.environ.get("BIOFLOW_DIR")
    if not bf or not os.path.exists(os.path.join(bf, "bioflow", "origin.py")):
        return  # 没有带 bioflow.origin 的 BioFlow 仓库就跳过
    proj = tmp_path / "projects" / "demo"
    script = proj / "scripts" / "volcano.py"
    script.parent.mkdir(parents=True)
    script.write_text("print('volcano v1')\n", encoding="utf-8")
    make = tmp_path / "make.py"
    make.write_text(f"""
import sys; sys.path.insert(0, {bf!r})
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from pathlib import Path
from bioflow import provenance as pv, figures
p = Path({str(proj)!r})
(p / "plan.yaml").write_text("topic: demo\\n")
pv.start_run(p, seed=7, argv=[{str(script)!r}])
figures.save_plot_data(pd.DataFrame({{"x": [1.0, 2.0], "y": [3.0, 4.0]}}), p, "volcano")
df = figures.load_plot_data(p, "volcano")
fig, ax = plt.subplots(); ax.plot(df["x"], df["y"])
figures.save_figure(fig, p / "results" / "figures" / "Figure01", check=False)
pv.finish_run(p, "done")
""", encoding="utf-8")
    cmd = f"python {script}"
    tr = tmp_path / "brain" / "conv-a" / "transcript.jsonl"
    write_transcript(tr, cmd)
    log = tmp_path / "tool_log.jsonl"
    log.write_text(json.dumps({"t": time.time() - 2, "phase": "start", "tool": "run_command", "conversation_id": "conv-a",
                               "command": cmd, "transcript": str(tr)}) + "\n")
    venv = os.path.join(bf, ".venv", "Scripts", "python.exe") if os.name == "nt" else os.path.join(bf, ".venv", "bin", "python")
    py = venv if os.path.exists(venv) else sys.executable
    r = subprocess.run([py, str(make)], capture_output=True, text=True, encoding="utf-8", timeout=180, cwd=bf)
    assert r.returncode == 0, r.stderr[-2000:]
    env = {**os.environ, "BIOFLOW_AGENT_LOG": str(log), "BIOFLOW_PROJECTS": str(tmp_path / "projects"), "PYTHONUTF8": "1"}
    msg = json.dumps({"jsonrpc": "2.0", "id": 1, "method": "tools/call",
                      "params": {"name": "origin_data", "arguments": {"path": str(proj / "results" / "figures" / "Figure01.png")}}})
    out = subprocess.run([sys.executable, SERVER], input=msg + "\n", capture_output=True, text=True, encoding="utf-8", timeout=180, env=env)
    o = json.loads(out.stdout)["result"]["structuredContent"]
    assert o["ok"] and o["recorded"], o
    assert "volcano v1" in o["code"]["script"]["text"]
    assert o["env"]["seed"] == 7
    c = o["conversation"]
    assert c["found"] and c["conversation_id"] == "conv-a" and c["user"] == "把火山图画出来", c
    assert c["answer"].startswith("画好了") and c["how"] == "time"
