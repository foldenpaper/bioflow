"""scripts/colab_watch.py：Colab 运行结束的记录 → 叫醒开跑它的对话。"""
import importlib
import json
import os
import sys
import time

SCRIPTS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "harness", "antigravity", "scripts")


def load(tmp_path, monkeypatch):
    home = tmp_path / "mh"
    monkeypatch.setenv("BIOFLOW_AGENT_HOME", str(home))
    monkeypatch.setenv("BIOFLOW_AGENT_STATE", str(home / "sessions"))
    monkeypatch.setenv("BIOFLOW_AGENT_LOG", str(home / "tool_log.jsonl"))
    monkeypatch.delenv("BIOFLOW_PROJECTS", raising=False)
    sys.path.insert(0, SCRIPTS)
    for m in ("handoff_core", "colab_watch"):
        sys.modules.pop(m, None)
    cw = importlib.import_module("colab_watch")
    return cw, home


def test_wakes_the_conversation_that_started_the_run(tmp_path, monkeypatch):
    cw, home = load(tmp_path, monkeypatch)
    base = tmp_path / "projects"
    (base / "_runs").mkdir(parents=True)
    (home / "sessions").mkdir(parents=True)
    (home / "sessions" / "convA.json").write_text(json.dumps({"base": str(base)}))
    events = base / "_runs" / "events.jsonl"
    events.write_text(json.dumps({"event": "run_end", "session": "old"}) + "\n")
    sent = []
    fake = lambda text, target, title, conversation: sent.append((text, conversation)) or {"ok": True}
    assert cw.watch_once(deliver=fake) == 0          # 第一次只记位置，不补发旧记录
    t0 = time.time()
    (home / "tool_log.jsonl").write_text("\n".join(json.dumps(r) for r in [
        {"t": t0 - 3000, "conversation_id": "too-old", "command": "python -m bioflow.colab_monitor run bf x.py"},
        {"t": t0 - 5, "conversation_id": "convB", "command": "cd ~/code/bioflow && .venv/bin/python -m bioflow.colab_monitor run bf notebooks/run_plan.py --project P --detach"},
        {"t": t0 - 4, "conversation_id": "convC", "command": "python -m bioflow.colab_monitor run other x.py"},
    ]) + "\n")
    iso = lambda t: time.strftime("%Y-%m-%dT%H:%M:%S+00:00", time.gmtime(t))
    ev = {"event": "run_end", "session": "bf", "project": "P", "script": "notebooks/run_plan.py", "rc": 1,
          "ok": False, "started": iso(t0), "ended": iso(t0 + 600), "log": "/tmp/run.log",
          "log_tail": ["Traceback", "KeyError: 'condition'"]}
    with open(events, "a") as f:
        f.write(json.dumps(ev) + "\n" + '{"event": "run_end", "sess')   # 半行：留到下一轮
    assert cw.watch_once(deliver=fake) == 1
    text, conv = sent[-1]
    assert conv == "convB"
    assert "没有跑成" in text and "KeyError" in text and "bioflow decisions P" in text and "bioflow review P" in text
    assert cw.watch_once(deliver=fake) == 0          # 不重复投
    with open(events, "a") as f:
        f.write('ion": "bf2", "ok": true, "rc": 0, "started": "%s"}\n' % iso(t0 + 700))
    assert cw.watch_once(deliver=fake) == 1 and "成功跑完" in sent[-1][0] and sent[-1][1] is None


def test_worker_imports_watch():
    src = open(os.path.join(SCRIPTS, "..", "sidecars", "handoff", "worker.py"), encoding="utf-8").read()
    assert "colab_watch.watch_once()" in src
