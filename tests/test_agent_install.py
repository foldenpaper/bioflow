import json
import subprocess
import sys

from bioflow import __version__, agent_install as ai


def test_install_builds_plugin_and_settings(tmp_path):
    home = tmp_path / "home"
    gem = home / ".gemini"
    (gem / "my-harness").mkdir(parents=True)
    (gem / "my-harness" / "tool_log.jsonl").write_text("{}\n")
    settings = gem / "antigravity-cli" / "settings.json"
    settings.parent.mkdir(parents=True)
    settings.write_text(json.dumps({"model": "Gemini 4 Neon", "permissions": {"allow": ["mcp(bioflow_cli/*)"],
                                                                                "deny": ["command(git push)"]}}))
    hooks = gem / "config" / "hooks.json"
    hooks.parent.mkdir(parents=True)
    hooks.write_text(json.dumps({"my-harness-tool-log": {}, "mine": {}}))
    (gem / "config" / "config.json").write_text(json.dumps({"sidecars": {"x/y": {"projectId": "p1"}}}))

    lines = []
    dest = ai.install(home=home, agy=None, out=lines.append)
    for _ in range(2):  # idempotent
        ai.install(home=home, agy=None, out=lines.append)

    assert (dest / "plugin.json").exists() and (dest / "hooks.json").exists()
    assert json.loads((dest / "plugin.json").read_text(encoding="utf-8"))["version"] == __version__
    assert (dest / "bioflow_dir.txt").read_text(encoding="utf-8").strip() == str(ai.ROOT)
    assert (dest / "skills" / "figures" / "SKILL.md").exists()
    assert not list(dest.rglob("__pycache__"))

    s = json.loads(settings.read_text(encoding="utf-8"))
    assert s["model"] == "Gemini 4 Neon" and s["permissions"]["deny"] == ["command(git push)"]
    allow, ask = s["permissions"]["allow"], s["permissions"]["ask"]
    assert "mcp(bioflow_cli/*)" not in allow
    assert "mcp(bioflow_cli/status)" in allow and "mcp(bioflow_cli/add_todo)" in ask
    assert len(allow) == len(set(allow)) and "mcp(bioflow_cli/add_todo)" not in allow
    assert list(settings.parent.glob("settings.json.bak-*"))

    assert json.loads(hooks.read_text(encoding="utf-8")) == {"mine": {}}
    side = json.loads((gem / "config" / "config.json").read_text(encoding="utf-8"))["sidecars"]["bioflow/handoff"]
    assert side == {"enabled": True, "projectId": "p1"}
    assert (gem / "bioflow" / "tool_log.jsonl").exists() and not (gem / "my-harness").exists()

    # Updating over an older installed plugin replaces version & removes stale files
    (dest / "agents").mkdir(parents=True, exist_ok=True)
    (dest / "agents" / "bioflow-reviewer.md").write_text("old", encoding="utf-8")
    (dest / "plugin.json").write_text(json.dumps({"name": "bioflow", "version": "0.7.1"}), encoding="utf-8")
    ai.install(home=home, agy=None, out=lines.append)
    assert json.loads((dest / "plugin.json").read_text(encoding="utf-8"))["version"] == __version__
    assert not (dest / "agents" / "bioflow-reviewer.md").exists()

    ai.uninstall(home=home, out=lines.append)
    assert not dest.exists()


def test_build_plugin_windows_rewrites_configs(tmp_path):
    dest = tmp_path / "bioflow"
    ai.build_plugin(dest, platform="nt")
    hooks = json.loads((dest / "hooks.json").read_text(encoding="utf-8"))
    assert "python3 " not in json.dumps(hooks) and "-X utf8" in json.dumps(hooks)
    mcp = json.loads((dest / "mcp_config.json").read_text(encoding="utf-8"))["mcpServers"]["cli"]
    assert mcp["command"] != "python3" and mcp["env"]["PYTHONUTF8"] == "1"
    assert mcp["env"]["BIOFLOW_DIR"] == str(ai.ROOT)
    sc = json.loads((dest / "sidecars" / "handoff" / "sidecar.json").read_text(encoding="utf-8"))
    assert sc["command"] != "python3" and sc["args"] == ["-X", "utf8", "worker.py"]


def test_every_mcp_tool_has_a_permission():
    msgs = [{"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {}},
            {"jsonrpc": "2.0", "id": 2, "method": "tools/list"}]
    out = subprocess.run([sys.executable, "-m", "bioflow", "mcp"], input="\n".join(json.dumps(m) for m in msgs),
                         capture_output=True, text=True, encoding="utf-8", timeout=60).stdout.splitlines()
    names = {t["name"] for t in json.loads(out[1])["result"]["tools"]}
    assert names == set(ai.READ_TOOLS) | set(ai.WRITE_TOOLS)
