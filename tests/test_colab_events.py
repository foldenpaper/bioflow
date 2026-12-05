"""colab_monitor records every run's end in _runs/events.jsonl (the plugin wakes the chat from it)."""
import json
import subprocess

import pytest

from bioflow import colab_monitor as cm


def _fake_colab(monkeypatch, rc):
    calls = []

    def fake_run(cmd, **kw):
        calls.append(cmd)
        if "-f" in cmd and kw.get("stdout") is not None:
            kw["stdout"].write("step 1\nstep 2 done\n")
        return subprocess.CompletedProcess(cmd, rc if "-f" in cmd else 0, "", "")

    monkeypatch.setattr(cm, "colab_bin", lambda: "/usr/bin/colab")
    monkeypatch.setattr(cm.subprocess, "run", fake_run)
    import bioflow.envinspect as ei
    monkeypatch.setattr(ei, "snapshot", lambda *a, **k: None)
    return calls


@pytest.mark.parametrize("rc", [0, 2])
def test_run_end_event(tmp_path, monkeypatch, rc):
    _fake_colab(monkeypatch, rc)
    log = tmp_path / "run.log"
    got = cm.run_script(tmp_path, "s1", "job.py", {}, None, str(log))
    assert got == rc
    ev = [json.loads(x) for x in (tmp_path / "_runs" / "events.jsonl").read_text().splitlines()]
    assert len(ev) == 1 and ev[0]["event"] == "run_end" and ev[0]["session"] == "s1"
    assert ev[0]["rc"] == rc and ev[0]["ok"] is (rc == 0) and ev[0]["script"] == "job.py"
    assert ev[0]["log_tail"][-1] == "step 2 done"
    rec = json.loads((tmp_path / "_runs" / "s1.json").read_text())
    assert rec["rc"] == rc and rec["ended"] and rec["started"]


def test_run_end_event_on_crash(tmp_path, monkeypatch):
    monkeypatch.setattr(cm, "colab_bin", lambda: "/usr/bin/colab")

    def boom(cmd, **kw):
        raise subprocess.TimeoutExpired(cmd, 120)

    monkeypatch.setattr(cm.subprocess, "run", boom)
    import bioflow.envinspect as ei
    monkeypatch.setattr(ei, "snapshot", lambda *a, **k: None)
    with pytest.raises(subprocess.TimeoutExpired):
        cm.run_script(tmp_path, "s2", "job.py", {}, None, None)
    ev = json.loads((tmp_path / "_runs" / "events.jsonl").read_text().splitlines()[-1])
    assert ev["session"] == "s2" and ev["ok"] is False and str(ev["rc"]).startswith("error")


def test_detach_returns_at_once(tmp_path, monkeypatch):
    seen = {}

    class P:
        def __init__(self, args, **kw):
            seen["args"], seen["kw"] = args, kw

    monkeypatch.setattr(cm.subprocess, "Popen", P)
    cm.main(["--base", str(tmp_path), "run", "s3", "job.py", "--detach"])
    assert "--detach" not in seen["args"] and seen["args"][-2:] == ["s3", "job.py"]
    assert seen["args"][3:5] == ["--base", str(tmp_path)]
    assert (tmp_path / "_runs" / "s3.out").exists()
