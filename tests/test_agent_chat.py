"""Notebook chat box -> Antigravity CLI. Uses tests/fixtures/fake_agy.py, never the real agy."""
import json
import os
import sys
import threading
import time
import urllib.error
import urllib.request
from pathlib import Path

import pytest

from bioflow import agent_chat, notebook as nb
from bioflow.project import ROOT

FAKE = Path(__file__).parent / "fixtures" / "fake_agy.py"
pytestmark = pytest.mark.skipif(os.name == "nt", reason="the fake agy is a shebang script")


def _proj(base):
    p = base / "p"
    p.mkdir()
    (p / "project.json").write_text(json.dumps({"topic": "Liver IR"}), encoding="utf-8")
    nb.init_notebook(p, [{"id": "GSE1", "title": "t", "modality": "scRNA-seq"}])
    return p


@pytest.fixture
def fake(monkeypatch, tmp_path):
    log = tmp_path / "agy_calls.jsonl"
    monkeypatch.setenv("BIOFLOW_AGY", str(FAKE))
    monkeypatch.setenv("FAKE_AGY_LOG", str(log))
    monkeypatch.setenv("GEMINI_API_KEY", "should-not-leak")
    return log


def _calls(log):
    return [json.loads(x) for x in log.read_text().splitlines()]


def test_status_without_agy(monkeypatch):
    monkeypatch.setenv("BIOFLOW_AGY", "/nonexistent/agy")
    st = agent_chat.status()
    assert not st["installed"] and "agy" in st["hint"]
    evs = list(agent_chat.chat(Path("."), "p", Path("."), "hi"))
    assert evs[-1]["status"] == "NOT_INSTALLED"


def test_chat_streams_and_continues(tmp_path, fake):
    p = _proj(tmp_path)
    assert agent_chat.status()["version"].startswith("agy 9.9.9")
    evs = list(agent_chat.chat(tmp_path, "p", p, "现在卡在哪一步？"))
    kinds = [e["type"] for e in evs]
    assert kinds[0] == "start" and kinds[-1] == "done" and "tool" in kinds
    texts = [e["text"] for e in evs if e["type"] == "text"]
    assert texts[-1] == "结论：一切正常。"          # deltas + a full DONE text are not doubled
    assert evs[-1]["status"] == "SUCCESS" and evs[-1]["conversation_id"] == "conv-0001"
    call = _calls(fake)[0]
    assert call["cwd"] == str(ROOT) and not call["has_key"] and call["projects"] == str(tmp_path)
    prompt = call["argv"][call["argv"].index("-p") + 1]
    assert "当前课题 id：p" in prompt and "Liver IR" in prompt and prompt.endswith("现在卡在哪一步？")
    assert "--dangerously-skip-permissions" not in call["argv"] and "--conversation" not in call["argv"]
    assert call["argv"][call["argv"].index("--output-format") + 1] == "stream-json"
    # second turn continues the same conversation, with a short context line
    list(agent_chat.chat(tmp_path, "p", p, "再说一遍"))
    a2 = _calls(fake)[1]["argv"]
    assert a2[a2.index("--conversation") + 1] == "conv-0001"
    assert a2[a2.index("-p") + 1].startswith("[BioFlow 笔记本 · 当前课题 p]")
    # 新对话 starts fresh
    agent_chat.new_conversation(p)
    assert agent_chat.last_conversation(p) is None
    list(agent_chat.chat(tmp_path, "p", p, "新问题"))
    assert "--conversation" not in _calls(fake)[2]["argv"]
    roles = [r["role"] for r in agent_chat.history(p)]
    assert roles == ["user", "agent", "user", "agent", "new", "user", "agent"]
    agent_row = agent_chat.history(p)[1]
    assert agent_row["tools"][0]["name"] == "status" and "1 project" in agent_row["tools"][0]["output"]


def test_auth_error_gives_login_hint(tmp_path, fake, monkeypatch):
    p = _proj(tmp_path)
    monkeypatch.setenv("FAKE_AGY_MODE", "auth")
    done = list(agent_chat.chat(tmp_path, "p", p, "hi"))[-1]
    assert done["status"] == "ERROR" and "登录" in done["hint"]


def test_approval_is_reported_not_bypassed(tmp_path, fake, monkeypatch):
    p = _proj(tmp_path)
    monkeypatch.setenv("FAKE_AGY_MODE", "approval")
    evs = list(agent_chat.chat(tmp_path, "p", p, "帮我加一条待办"))
    assert any(e["type"] == "notice" and e["approval"] for e in evs)
    tool = next(e for e in evs if e["type"] == "tool" and e["name"] == "add_todo")
    assert tool["error"] == "needs approval"
    assert "批准" in evs[-1]["hint"] and "agy --conversation conv-0001" in evs[-1]["hint"]
    assert nb.read_todos(p) == []


def test_stop_and_busy(tmp_path, fake, monkeypatch):
    p = _proj(tmp_path)
    monkeypatch.setenv("FAKE_AGY_MODE", "slow")
    gen = agent_chat.chat(tmp_path, "p", p, "慢慢来")
    assert next(gen)["type"] == "start"
    with pytest.raises(ValueError):
        next(agent_chat.chat(tmp_path, "p", p, "插队"))
    t0 = time.time()
    threading.Timer(0.5, lambda: agent_chat.stop("p")).start()
    done = list(gen)[-1]
    assert time.time() - t0 < 15 and done["status"] != "SUCCESS"
    assert not agent_chat.is_running("p")


def test_web_endpoints(tmp_path, fake):
    from http.server import ThreadingHTTPServer
    from bioflow import notebook_server
    _proj(tmp_path)
    srv = ThreadingHTTPServer(("127.0.0.1", 0), notebook_server.make_handler(tmp_path))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    url = f"http://127.0.0.1:{srv.server_address[1]}"

    def post(path, body):
        return urllib.request.urlopen(urllib.request.Request(url + path, method="POST", data=json.dumps(body).encode(),
                                                             headers={"Content-Type": "application/json"}))
    try:
        st = json.load(urllib.request.urlopen(url + "/api/agent?project=p"))
        assert st["status"]["installed"] and st["history"] == [] and not st["running"]
        r = post("/api/agent/chat", {"project": "p", "message": "你好"})
        assert r.headers["Content-Type"].startswith("application/x-ndjson")
        evs = [json.loads(x) for x in r.read().decode().splitlines()]
        assert evs[-1]["type"] == "done" and evs[-1]["text"] == "结论：一切正常。"
        st = json.load(urllib.request.urlopen(url + "/api/agent?project=p"))
        assert st["conversation_id"] == "conv-0001" and len(st["history"]) == 2
        with pytest.raises(urllib.error.HTTPError) as e:
            post("/api/agent/chat", {"project": "p", "message": "  "})
        assert e.value.code == 400
        assert json.load(post("/api/agent/new", {"project": "p"}))["ok"]
        assert b"agent.js" in urllib.request.urlopen(url + "/").read()
    finally:
        srv.shutdown()
    ro = ThreadingHTTPServer(("127.0.0.1", 0), notebook_server.make_handler(tmp_path, readonly=True))
    threading.Thread(target=ro.serve_forever, daemon=True).start()
    try:
        with pytest.raises(urllib.error.HTTPError) as e:
            urllib.request.urlopen(urllib.request.Request(
                f"http://127.0.0.1:{ro.server_address[1]}/api/agent/chat", method="POST",
                data=b'{"project":"p","message":"x"}', headers={"Content-Type": "application/json"}))
        assert e.value.code == 403
    finally:
        ro.shutdown()
