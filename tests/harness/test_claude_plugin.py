"""The Claude Code plugin is generated from skills/*.md and the Antigravity scripts; check the build and the hook adapter."""
import importlib.util
import json
import subprocess
import sys
import zipfile
from pathlib import Path

from bioflow import __version__

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location("claude_build", ROOT / "harness" / "claude" / "build.py")
build = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(build)


def test_plugin_matches_repo_skills(tmp_path):
    out = tmp_path / "plugin"
    names = build.build_plugin(out)
    manifest = json.loads((out / ".claude-plugin" / "plugin.json").read_text(encoding="utf-8"))
    assert manifest["name"] == "bioflow" and manifest["version"] == __version__
    for name, src in build.repo_skills().items():
        assert (out / "skills" / name / "SKILL.md").read_text(encoding="utf-8") == src.read_text(encoding="utf-8")
    assert {"bioflow-core", "bioinfo-plot-atlas"} <= set(names)
    assert (out / "bioflow_dir.txt").read_text(encoding="utf-8").strip() == str(ROOT)
    for f in ("bioflow_mcp.py", "bioflow_hooks.py", "platform_util.py", "claude_hooks.py"):
        assert (out / "scripts" / f).is_file()
    hooks = json.loads((out / "hooks" / "hooks.json").read_text(encoding="utf-8"))["hooks"]
    assert set(hooks) == {"SessionStart", "PreToolUse"}
    commands = {p.stem for p in (out / "commands").glob("*.md")}
    assert commands == {"status", "plan", "run", "decide", "review", "report"}


def test_marketplace_points_at_build_output():
    market = json.loads((ROOT / ".claude-plugin" / "marketplace.json").read_text(encoding="utf-8"))
    assert market["plugins"][0]["source"] == "./" + build.OUT.relative_to(ROOT).as_posix()


def test_app_zip_is_skills_only(tmp_path):
    zpath = build.build_app_zip(tmp_path)
    names = zipfile.ZipFile(zpath).namelist()
    assert ".claude-plugin/plugin.json" in names
    assert "skills/bioflow-core/SKILL.md" in names
    assert not any(n.startswith(("commands/", "hooks/", "scripts/", ".mcp.json", "bioflow_dir")) for n in names)
    manifest = json.loads(zipfile.ZipFile(zpath).read(".claude-plugin/plugin.json"))
    assert manifest["name"] == build.APP_NAME


def _hook(plugin, mode, event, tmp_path):
    env = {"HOME": str(tmp_path), "BIOFLOW_DIR": str(ROOT), "PATH": "/usr/bin:/bin"}
    out = subprocess.run([sys.executable, str(plugin / "scripts" / "claude_hooks.py"), mode],
                         input=json.dumps(event), capture_output=True, text=True, env=env, timeout=30)
    assert out.returncode == 0
    return json.loads(out.stdout or "{}")


def test_pre_tool_hard_rules(tmp_path):
    plugin = tmp_path / "plugin"
    build.build_plugin(plugin)
    res = _hook(plugin, "pre-tool", {"session_id": "x", "tool_name": "Edit",
                                     "tool_input": {"file_path": str(ROOT / "style.json")}}, tmp_path)
    assert res["hookSpecificOutput"]["permissionDecision"] == "ask"
    # outside a BioFlow session nothing is decided for unrelated commands
    assert _hook(plugin, "pre-tool", {"session_id": "x", "tool_name": "Bash",
                                      "tool_input": {"command": "git push"}}, tmp_path) == {}
    assert _hook(plugin, "pre-tool", {"session_id": "x", "tool_name": "Read", "tool_input": {}}, tmp_path) == {}
    assert _hook(plugin, "pre-tool", "not an event", tmp_path) == {}
