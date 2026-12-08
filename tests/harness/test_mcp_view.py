"""插件 MCP 服务的笔记本视图部分。运行：python3 -m pytest -q tests（或 python3 tests/test_mcp_view.py）。
需要 BIOFLOW_DIR 指向 BioFlow 仓库、BIOFLOW_PROJECTS 指向有课题的目录时，才测真实数据那一项。"""
import json
import os
import subprocess
import sys

SERVER = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "harness", "antigravity", "scripts", "bioflow_mcp.py")


def session(*msgs):
    lines = "".join(json.dumps({"jsonrpc": "2.0", "id": i + 1, **m}) + "\n" for i, m in enumerate(msgs))
    out = subprocess.run([sys.executable, SERVER], input=lines, capture_output=True, text=True, timeout=180)
    return [json.loads(x) for x in out.stdout.splitlines()]


def test_view_is_declared():
    init, tools, res, read = session({"method": "initialize", "params": {"protocolVersion": "2025-06-18"}},
                                     {"method": "tools/list"}, {"method": "resources/list"},
                                     {"method": "resources/read", "params": {"uri": "ui://bioflow/notebook.html"}})
    assert "resources" in init["result"]["capabilities"]
    by = {t["name"]: t for t in tools["result"]["tools"]}
    nb = by["notebook"]["_meta"]
    assert nb["ui"]["resourceUri"] == "ui://bioflow/notebook.html"
    assert {e["type"] for e in nb["com.google.antigravity/ui"]["entrypoints"]} == {"aux_pane"}   # 全页 global 没有 ui/message，不用
    assert by["notebook_data"]["_meta"]["ui"]["visibility"] == ["app"]
    assert by["open_notebook"]["_meta"]["ui"]["visibility"] == ["app"]
    assert "_meta" not in by["status"]                       # 原来的工具不变
    fv = {n: by[n]["_meta"]["com.google.antigravity/ui"]["entrypoints"][0] for n in ("figure_view", "yaml_view")}
    assert fv["figure_view"]["type"] == "file" and fv["figure_view"]["extensions"] == [".png"]
    assert fv["yaml_view"]["extensions"] == [".yaml", ".yml"]
    assert by["table_view"]["_meta"]["com.google.antigravity/ui"]["entrypoints"][0]["extensions"] == [".csv", ".tsv"]
    assert by["origin_data"]["_meta"]["ui"]["visibility"] == ["app"]
    assert by["locate_file"]["_meta"]["ui"]["visibility"] == ["app"]
    assert res["result"]["resources"][0]["mimeType"] == "text/html;profile=mcp-app"
    c = read["result"]["contents"][0]
    assert c["mimeType"] == "text/html;profile=mcp-app" and "ui/initialize" in c["text"]
    assert "http" not in json.dumps(c.get("_meta", {}))       # 不请求任何外部网络权限


def test_notebook_data_from_real_projects():
    if not (os.environ.get("BIOFLOW_DIR") and os.environ.get("BIOFLOW_PROJECTS")):
        return  # 没有真实环境就跳过
    (r,) = session({"method": "tools/call", "params": {"name": "notebook", "arguments": {}}})
    res = r["result"]
    assert not res["isError"], res["content"][0]["text"]
    assert res["structuredContent"]["topics"] and "BioFlow 笔记本" in res["content"][0]["text"]


def test_fileview_resource():
    (read,) = session({"method": "resources/read", "params": {"uri": "ui://bioflow/fileview.html"}})
    c = read["result"]["contents"][0]
    assert c["mimeType"] == "text/html;profile=mcp-app" and "locate_file" in c["text"] and "resources/read" in c["text"]


def test_locate_file_finds_figure_and_check(tmp_path):
    import base64
    if not os.environ.get("BIOFLOW_DIR"):
        return
    fig = tmp_path / "demo" / "results" / "figures"
    fig.mkdir(parents=True)
    (tmp_path / "demo" / "project.json").write_text('{"name": "demo", "topic": "t"}')
    data = b"\x89PNG fake image bytes " * 50
    (fig / "Figure01.png").write_bytes(data)
    (fig / "Figure01.check.json").write_text(json.dumps({"ok": False, "issues": ["font too small"]}))
    args = {"name": "Figure01.png", "size": len(data), "head": base64.b64encode(data[:4096]).decode(),
            "tail": base64.b64encode(data[-4096:]).decode()}
    env = {**os.environ, "BIOFLOW_PROJECTS": str(tmp_path)}
    msg = json.dumps({"jsonrpc": "2.0", "id": 1, "method": "tools/call", "params": {"name": "locate_file", "arguments": args}})
    out = subprocess.run([sys.executable, SERVER], input=msg + "\n", capture_output=True, text=True, timeout=120, env=env)
    r = json.loads(out.stdout)["result"]["structuredContent"]
    assert r["found"] and r["project"] == "demo" and r["kind"] == "figure"
    assert r["check"]["issues"] == ["font too small"]
    args["size"] += 1                                         # 大小对不上就认不出
    msg = json.dumps({"jsonrpc": "2.0", "id": 1, "method": "tools/call", "params": {"name": "locate_file", "arguments": args}})
    out = subprocess.run([sys.executable, SERVER], input=msg + "\n", capture_output=True, text=True, timeout=120, env=env)
    assert not json.loads(out.stdout)["result"]["structuredContent"]["found"]


if __name__ == "__main__":
    test_view_is_declared()
    test_notebook_data_from_real_projects()
    print("ok")


def test_handoff_uses_agentapi(tmp_path):
    fake, log, sess = tmp_path / "agentapi", tmp_path / "calls.log", tmp_path / "sessions"
    fake.write_text(f'#!/bin/sh\necho "$@" >> {log}\n[ "$1" = "send-message" ] && echo "$@" | grep -q gone && exit 1\necho ok\n')
    fake.chmod(0o755)
    sess.mkdir()
    env = {**os.environ, "AGENTAPI": str(fake), "BIOFLOW_AGENT_STATE": str(sess), "ANTIGRAVITY_LS_ADDRESS": "x"}

    def call(target):
        msg = json.dumps({"jsonrpc": "2.0", "id": 1, "method": "tools/call",
                          "params": {"name": "handoff", "arguments": {"text": "看状态", "target": target}}})
        out = subprocess.run([sys.executable, SERVER], input=msg + "\n", capture_output=True, text=True, timeout=60, env=env)
        return json.loads(out.stdout)["result"]["structuredContent"]

    assert call("current")["how"] == "new"                    # 没有 BioFlow 对话：新开
    (sess / "conv1.json").write_text("{}")
    r = call("current")
    assert r["ok"] and r["how"] == "current" and r["conversation_id"] == "conv1"
    (sess / "conv1.json").rename(sess / "gone.json")
    assert call("current")["how"] == "new"                    # 对话不在了：退回新开
    lines = log.read_text().splitlines()
    assert lines[1] == "send-message --as-user conv1 看状态" and lines[0].startswith("new-conversation")


def test_handoff_queues_to_sidecar(tmp_path):
    """MCP 服务没有 ANTIGRAVITY_LS_ADDRESS：任务写进 outbox，由 sidecar 投递并回结果。"""
    fake, log = tmp_path / "agentapi", tmp_path / "calls.log"
    fake.write_text(f'#!/bin/sh\necho "$@" >> {log}\necho ok\n')
    fake.chmod(0o755)
    env = {k: v for k, v in os.environ.items() if k != "ANTIGRAVITY_LS_ADDRESS"}
    env.update(AGENTAPI=str(fake), BIOFLOW_AGENT_HOME=str(tmp_path / "h"))
    msg = json.dumps({"jsonrpc": "2.0", "id": 1, "method": "tools/call",
                      "params": {"name": "handoff", "arguments": {"text": "看状态", "target": "new"}}})

    def call():
        out = subprocess.run([sys.executable, SERVER], input=msg + "\n", capture_output=True, text=True, timeout=60, env=env)
        return json.loads(out.stdout)["result"]["structuredContent"]

    r = call()                                           # 助手没在跑：马上说清楚
    assert not r["ok"] and "sidecar" in r["error"]
    worker = os.path.join(os.path.dirname(SERVER), "..", "sidecars", "handoff", "worker.py")
    subprocess.run([sys.executable, worker, "--once"], env=env, check=True, capture_output=True)  # 写心跳
    p = subprocess.Popen([sys.executable, SERVER], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, env=env)
    p.stdin.write(msg + "\n"); p.stdin.flush()
    import time
    for _ in range(40):                                  # 模拟 sidecar 每轮处理
        time.sleep(0.2)
        subprocess.run([sys.executable, worker, "--once"], env=env, capture_output=True)
        if log.exists():
            break
    r = json.loads(p.stdout.readline())["result"]["structuredContent"]
    p.stdin.close(); p.wait(timeout=10)
    assert r["ok"] and r["how"] == "new"
    assert log.read_text().startswith("new-conversation --title=BioFlow -- 看状态")
