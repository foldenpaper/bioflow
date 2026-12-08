"""Install BioFlow into an agent harness: `python -m bioflow install-agent`, `python -m bioflow mcp`.

The Antigravity plugin lives in `harness/antigravity/` (rules, review subagent, hooks, MCP server,
cockpit views, the handoff sidecar). Antigravity's desktop App, IDE and `agy` CLI all read global
plugins from `~/.gemini/config/plugins/<name>/`, so one install serves all three.

`install()` builds the plugin in a staging folder (skills copied from `skills/*.md`, the repository
path written to `bioflow_dir.txt`, version = BioFlow's), validates it with `agy` when available,
installs it, sets tool permissions in `~/.gemini/antigravity-cli/settings.json` (read tools allowed,
write tools "ask"), enables the handoff sidecar in `~/.gemini/config/config.json`, and moves state
left by the old my-harness repository (`~/.gemini/my-harness/`) to `~/.gemini/bioflow/`.
Every JSON file it changes is backed up first (`<file>.bak-<time>`). Running it again updates.
"""
from __future__ import annotations

import json
import os
import re
import runpy
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from . import __version__

ROOT = Path(__file__).resolve().parent.parent
PLUGIN_SRC = ROOT / "harness" / "antigravity"
NAME = "bioflow"

READ_TOOLS = ["status", "edits", "decisions", "gate", "review", "memory_brief", "methods",
              "notebook", "notebook_data", "open_notebook",  # cockpit side pane (open_notebook starts the local page)
              "figure_view", "yaml_view", "table_view", "locate_file", "origin_data",  # file viewer
              "handoff"]  # cockpit "交给 agent": posts the clicked task into the conversation
WRITE_TOOLS = ["propose_lesson", "add_todo"]  # write files: ask every time
SERVERS = (f"{NAME}_cli", "cli")  # Antigravity names a plugin server <plugin>_<server>
OLD_HOOKS = ("my-harness-tool-log",)


def _load(path: Path) -> dict:
    if not path.exists():
        return {}
    shutil.copy(path, path.with_name(path.name + ".bak-" + time.strftime("%Y%m%d%H%M%S")))
    text = path.read_text(encoding="utf-8").strip()
    return json.loads(text) if text else {}


def _dump(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def copy_skills(src: Path, dst: Path) -> list[str]:
    """skills/<file>.md with a kebab-case `name:` -> dst/<name>/SKILL.md (the plugin's skill layout)."""
    names = []
    for f in sorted(src.glob("*.md")):
        text = f.read_text(encoding="utf-8")
        m = re.match(r"---\n(.*?)\n---\n", text, re.S)
        n = re.search(r"^name:\s*(\S+)", m.group(1), re.M) if m else None
        if not n or not re.fullmatch(r"[a-z0-9]+(-[a-z0-9]+)*", n.group(1)):
            continue
        (dst / n.group(1)).mkdir(parents=True, exist_ok=True)
        (dst / n.group(1) / "SKILL.md").write_text(text, encoding="utf-8")
        names.append(n.group(1))
    return names


def build_plugin(dest: Path, repo: Path = ROOT) -> list[str]:
    """Write a ready-to-install plugin folder at `dest` (must not exist). Returns the skill names."""
    shutil.copytree(PLUGIN_SRC, dest, ignore=shutil.ignore_patterns("__pycache__", "*.pyc", ".gitkeep"))
    meta = json.loads((dest / "plugin.json").read_text(encoding="utf-8"))
    meta["version"] = __version__
    _dump(dest / "plugin.json", meta)
    (dest / "bioflow_dir.txt").write_text(str(repo) + "\n", encoding="utf-8")
    return copy_skills(repo / "skills", dest / "skills")


def set_permissions(settings: Path) -> None:
    data = _load(settings)
    perm = data.setdefault("permissions", {})
    allow, ask = perm.setdefault("allow", []), perm.setdefault("ask", [])
    for srv in SERVERS:
        if f"mcp({srv}/*)" in allow:  # an early prototype allowed every tool
            allow.remove(f"mcp({srv}/*)")
        allow.extend(r for r in (f"mcp({srv}/{t})" for t in READ_TOOLS) if r not in allow)
        ask.extend(r for r in (f"mcp({srv}/{t})" for t in WRITE_TOOLS) if r not in ask)
    _dump(settings, data)


def enable_sidecar(config: Path) -> bool:
    """Turn on the handoff sidecar; reuse a projectId another sidecar already has. True if it has one."""
    data = _load(config)
    sc = data.setdefault("sidecars", {})
    pid = next((v.get("projectId") for v in sc.values() if isinstance(v, dict) and v.get("projectId")), None)
    entry = sc.setdefault(f"{NAME}/handoff", {})
    entry["enabled"] = True
    if pid and not entry.get("projectId"):
        entry["projectId"] = pid
    _dump(config, data)
    return bool(entry.get("projectId"))


def drop_old_hooks(hooks: Path) -> list[str]:
    if not hooks.exists():
        return []
    data = _load(hooks)
    gone = [k for k in OLD_HOOKS if data.pop(k, None) is not None]
    if gone:
        _dump(hooks, data)
    return gone


def migrate_state(gemini: Path) -> str:
    old, new = gemini / "my-harness", gemini / NAME
    if not old.is_dir():
        return ""
    if new.exists():
        return f"{old} 和 {new} 都在：新记录写到 {new}，旧的留着没动"
    old.rename(new)
    return f"已把旧记录 {old} 搬到 {new}"


def install(home: Path | None = None, repo: Path = ROOT, agy: str | None = "auto", out=print) -> Path:
    home = Path(home or Path.home())
    gemini = home / ".gemini"
    dest = gemini / "config" / "plugins" / NAME
    agy = shutil.which("agy") if agy == "auto" else agy

    out(f"1/5 生成插件（BioFlow {__version__}，仓库 {repo}）")
    with tempfile.TemporaryDirectory() as tmp:
        stage = Path(tmp) / NAME
        skills = build_plugin(stage, repo)
        out(f"    技能 {len(skills)} 个：{', '.join(skills)}")

        out("2/5 检查插件格式")
        if agy:
            res = subprocess.run([agy, "plugin", "validate", str(stage)], capture_output=True, text=True)
            msg = (res.stdout + res.stderr).strip()
            if msg:
                out("    " + msg.replace("\n", "\n    "))
            if res.returncode != 0:
                raise SystemExit("插件格式检查没过：把上面的输出发给维护 BioFlow 的 agent")
        else:
            out("    没找到 agy，跳过（只用桌面端也行）")

        out(f"3/5 安装到 {dest}")
        if agy:
            subprocess.run([agy, "plugin", "uninstall", NAME], capture_output=True, text=True)
            subprocess.run([agy, "plugin", "install", str(stage)], capture_output=True, text=True)
        if not (dest / "plugin.json").exists() and not (dest / ".antigravity-plugin" / "plugin.json").exists():
            if dest.exists():
                shutil.rmtree(dest)
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copytree(stage, dest)

    out("4/5 权限和后台助手")
    set_permissions(gemini / "antigravity-cli" / "settings.json")
    out(f"    直接放行：{', '.join(READ_TOOLS)}")
    out(f"    每次先问：{', '.join(WRITE_TOOLS)}")
    if not enable_sidecar(gemini / "config" / "config.json"):
        out("    ⚠ 投递助手 sidecar 还没有 projectId：在桌面端开一次对话后再运行本命令")
    for line in [f"已移除旧的全局钩子 {', '.join(g)}" for g in [drop_old_hooks(gemini / "config" / "hooks.json")] if g] \
            + [m for m in [migrate_state(gemini)] if m]:
        out("    " + line)

    out("5/5 装好了")
    out("    桌面端：完全退出 Antigravity（Cmd+Q）再打开，Customizations → Installed 里应有 BioFlow")
    out(f"    命令行：cd {repo} && agy，再用 /skills、/mcp、/hooks、/agents 检查")
    return dest


def uninstall(home: Path | None = None, out=print) -> None:
    dest = Path(home or Path.home()) / ".gemini" / "config" / "plugins" / NAME
    if shutil.which("agy"):
        subprocess.run(["agy", "plugin", "uninstall", NAME], capture_output=True, text=True)
    if dest.exists():
        shutil.rmtree(dest)
    out(f"已卸载 {dest}（权限规则和 ~/.gemini/{NAME}/ 里的记录留着）")


def check() -> int:
    """Read-only: plugin, MCP servers, skills, models, recent tool calls (harness/check.sh)."""
    return subprocess.call(["bash", str(ROOT / "harness" / "check.sh")])


def serve_mcp() -> None:
    """Run the plugin's MCP server on stdio, for any harness (Claude Code, Codex …) that speaks MCP."""
    os.environ.setdefault("BIOFLOW_DIR", str(ROOT))
    sys.argv = [str(PLUGIN_SRC / "scripts" / "bioflow_mcp.py")]
    runpy.run_path(sys.argv[0], run_name="__main__")
