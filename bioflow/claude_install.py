"""Install BioFlow into Claude Code / the Claude desktop app: `python -m bioflow install-agent --claude`.

Builds a one-plugin local marketplace from `harness/claude/` (manifest, hook adapter, workbench skill), the
shared scripts of `harness/antigravity/scripts/` and `skills/*.md`, then installs it with the `claude` CLI.
Claude keeps its own copy, so the plugin works whatever branch the repository is on; run it again to update.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
from pathlib import Path

from . import __version__
from .agent_install import PLUGIN_SRC, ROOT, _dump, _replace_tree, _windows_python, copy_skills

SRC = ROOT / "harness" / "claude"
NAME = "bioflow"
MARKET = "bioflow-local"
PLUGIN_ID = f"{NAME}@{MARKET}"
SHARED = ("bioflow_hooks.py", "bioflow_mcp.py", "platform_util.py", "handoff_core.py", "notebook_data.py",
          "file_data.py", "origin_data.py")


def market_dir(home: Path | None = None) -> Path:
    return Path(home or Path.home()) / ".local" / "share" / "bioflow" / "claude-marketplace"


def build(dest: Path, repo: Path = ROOT, platform: str | None = None) -> list[str]:
    """Write the marketplace folder at `dest` (replaced if it exists). Returns the skill names."""
    stage = dest.with_name(dest.name + ".new")
    shutil.rmtree(stage, ignore_errors=True)
    plug = stage / "plugins" / NAME
    shutil.copytree(SRC, plug, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    for f in SHARED:
        shutil.copy(PLUGIN_SRC / "scripts" / f, plug / "scripts" / f)
    manifest = plug / ".claude-plugin" / "plugin.json"
    _dump(manifest, {**json.loads(manifest.read_text(encoding="utf-8")), "version": __version__})
    (plug / "bioflow_dir.txt").write_text(str(repo) + "\n", encoding="utf-8")
    if (platform or os.name) == "nt":
        py = _windows_python(repo)
        hooks = plug / "hooks" / "hooks.json"
        data = json.loads(hooks.read_text(encoding="utf-8"))
        for groups in data["hooks"].values():
            for hook in (h for g in groups for h in g["hooks"]):
                hook["command"] = hook["command"].replace("python3 ", f'"{py}" -X utf8 ', 1)
        _dump(hooks, data)
        mcp = json.loads((plug / ".mcp.json").read_text(encoding="utf-8"))
        srv = mcp["mcpServers"]["bioflow"]
        srv["command"], srv["args"] = py, ["-X", "utf8", *srv["args"]]
        _dump(plug / ".mcp.json", mcp)
    skills = copy_skills(repo / "skills", plug / "skills")
    _dump(stage / ".claude-plugin" / "marketplace.json", {
        "name": MARKET, "owner": {"name": "foldenpaper"}, "description": "本机 BioFlow",
        "plugins": [{"name": NAME, "source": f"./plugins/{NAME}", "description": "BioFlow 生信工作台"}]})
    _replace_tree(stage, dest)
    shutil.rmtree(stage, ignore_errors=True)
    return ["workbench", *skills]


def _claude(*args: str) -> subprocess.CompletedProcess:
    exe = shutil.which("claude")
    if not exe:
        raise SystemExit("没找到 claude 命令：先装 Claude Code 命令行")
    return subprocess.run([exe, "plugin", *args], capture_output=True, text=True, encoding="utf-8", errors="replace")


def _must(*args: str) -> None:
    res = _claude(*args)
    if res.returncode:
        raise SystemExit(f"claude plugin {' '.join(args)} 失败：\n{(res.stdout + res.stderr).strip()}")


def install(out=print) -> Path:
    dest = market_dir()
    skills = build(dest)
    out(f"1/3 已生成插件 BioFlow {__version__}（{len(skills)} 个技能）：{dest}")
    _must("validate", str(dest / "plugins" / NAME))
    out("2/3 格式检查通过")
    _claude("uninstall", PLUGIN_ID)   # same version, new content: Claude only recopies on a fresh install
    _must("marketplace", "add", str(dest))
    _must("marketplace", "update", MARKET)
    _must("install", PLUGIN_ID)
    out(f"3/3 已安装 {PLUGIN_ID}：新开的 Claude 对话生效")
    return dest


def uninstall(out=print) -> None:
    _claude("uninstall", PLUGIN_ID)
    _claude("marketplace", "remove", MARKET)
    shutil.rmtree(market_dir(), ignore_errors=True)
    out(f"已卸载 {PLUGIN_ID}（~/.claude/bioflow/ 里的对话状态留着）")


def check(out=print) -> int:
    res = _claude("details", PLUGIN_ID)
    out((res.stdout + res.stderr).strip())
    return res.returncode
