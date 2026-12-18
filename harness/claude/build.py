#!/usr/bin/env python3
"""Build the BioFlow plugin for Claude Code and a zip for the Claude app. Standard library only.

    python3 harness/claude/build.py            # -> harness/claude/plugin/ and harness/claude/dist/*.zip

Sources stay where they are; the output is a generated copy (not in git):
  skills/*.md                                  -> plugin/skills/<frontmatter name>/SKILL.md (verbatim)
  harness/bioinfo-conventions/skills/*         -> plugin/skills/*
  harness/antigravity/scripts/*.py, ui/        -> plugin/scripts/, plugin/ui/ (MCP server, hard-rule logic)
  harness/claude/src/                          -> plugin/ (manifest, commands, hooks, core skill, adapter)

Two outputs:
  plugin/                      full plugin, installed with `claude plugin marketplace add <repo>` +
                               `claude plugin install bioflow@bioflow`; knows the repo through bioflow_dir.txt.
  dist/bioflow-skills.zip      skills-only plugin `bioflow-skills` for Settings → Plugins → Upload in the Claude app,
                               where no repository or local Python is available.
"""
from __future__ import annotations

import json
import re
import shutil
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SRC = HERE / "src"
OUT = HERE / "plugin"
DIST = HERE / "dist"
AGY = ROOT / "harness" / "antigravity"
CONVENTIONS_SKILLS = ROOT / "harness" / "bioinfo-conventions" / "skills"
NAME_RE = re.compile(r"[a-z0-9]+(-[a-z0-9]+)*")
APP_NAME = "bioflow-skills"


def version() -> str:
    text = (ROOT / "bioflow" / "__init__.py").read_text(encoding="utf-8")
    return re.search(r'__version__\s*=\s*"([^"]+)"', text).group(1)


def frontmatter(text: str) -> dict:
    m = re.match(r"---\r?\n(.*?)\r?\n---\r?\n", text, re.S)
    if not m:
        return {}
    out = {}
    for key in ("name", "description"):
        k = re.search(rf"^{key}:\s*(.+)$", m.group(1), re.M)
        if k:
            out[key] = k.group(1).strip()
    return out


def repo_skills() -> dict[str, Path]:
    """name -> source file for every skills/*.md with a valid frontmatter name."""
    found = {}
    for f in sorted((ROOT / "skills").glob("*.md")):
        fm = frontmatter(f.read_text(encoding="utf-8"))
        name = fm.get("name", "")
        if not NAME_RE.fullmatch(name) or not fm.get("description"):
            raise SystemExit(f"{f}: frontmatter needs a kebab-case name and a description")
        if name in found:
            raise SystemExit(f"duplicate skill name {name}: {found[name]} and {f}")
        found[name] = f
    return found


def copy_skills(dest: Path) -> list[str]:
    names = []
    for name, f in repo_skills().items():
        (dest / name).mkdir(parents=True, exist_ok=True)
        shutil.copyfile(f, dest / name / "SKILL.md")
        names.append(name)
    if CONVENTIONS_SKILLS.is_dir():
        for d in sorted(p for p in CONVENTIONS_SKILLS.iterdir() if (p / "SKILL.md").is_file()):
            shutil.copytree(d, dest / d.name)
            names.append(d.name)
    shutil.copytree(SRC / "skills" / "bioflow-core", dest / "bioflow-core")
    names.append("bioflow-core")
    for name in names:
        fm = frontmatter((dest / name / "SKILL.md").read_text(encoding="utf-8"))
        if fm.get("name") != name:
            raise SystemExit(f"skill folder {name} does not match its frontmatter name {fm.get('name')!r}")
        if len(fm.get("description", "")) > 1024:
            raise SystemExit(f"skill {name}: description longer than 1024 characters")
    return sorted(names)


def write_manifest(dest: Path, **override) -> None:
    manifest = json.loads((SRC / ".claude-plugin" / "plugin.json").read_text(encoding="utf-8"))
    manifest["version"] = version()
    manifest.update(override)
    (dest / ".claude-plugin").mkdir(parents=True, exist_ok=True)
    (dest / ".claude-plugin" / "plugin.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def build_plugin(out: Path = OUT) -> list[str]:
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    write_manifest(out)
    shutil.copytree(SRC / "commands", out / "commands")
    shutil.copytree(SRC / "hooks", out / "hooks")
    shutil.copyfile(SRC / ".mcp.json", out / ".mcp.json")
    (out / "scripts").mkdir()
    for f in sorted((AGY / "scripts").glob("*.py")):
        shutil.copyfile(f, out / "scripts" / f.name)
    shutil.copyfile(SRC / "scripts" / "claude_hooks.py", out / "scripts" / "claude_hooks.py")
    shutil.copytree(AGY / "ui", out / "ui")
    # the MCP server and hooks find the repository through this file (platform_util.resolve_bioflow_dir)
    (out / "bioflow_dir.txt").write_text(str(ROOT) + "\n", encoding="utf-8")
    return copy_skills(out / "skills")


def build_app_zip(dist: Path = DIST) -> Path:
    """Skills-only plugin for the Claude app: no commands, MCP or hooks (they need the local repository)."""
    stage = dist / APP_NAME
    if stage.exists():
        shutil.rmtree(stage)
    stage.mkdir(parents=True)
    write_manifest(stage, name=APP_NAME, displayName="BioFlow skills",
                   description="BioFlow 生信分析知识（bulk、单细胞、空间、蛋白/代谢、多组学、作图、报告），"
                               "用于 Claude 应用；运行分析需要本机的 BioFlow 仓库和 Claude Code 插件 bioflow。")
    copy_skills(stage / "skills")
    zpath = dist / f"{APP_NAME}.zip"
    if zpath.exists():
        zpath.unlink()
    with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as z:
        for f in sorted(stage.rglob("*")):
            if f.is_file():
                z.write(f, f.relative_to(stage).as_posix())
    shutil.rmtree(stage)
    return zpath


def main() -> int:
    skills = build_plugin()
    zpath = build_app_zip()
    print(f"plugin  {OUT.relative_to(ROOT)}  (bioflow {version()}, {len(skills)} skills: {', '.join(skills)})")
    print(f"app zip {zpath.relative_to(ROOT)}  ({zpath.stat().st_size // 1024} KB)")
    print("install in Claude Code:\n"
          f"  claude plugin marketplace add {ROOT}\n"
          "  claude plugin install bioflow@bioflow\n"
          "update after a git pull: rerun this script, then `claude plugin marketplace update bioflow` "
          "and `claude plugin update bioflow@bioflow`")
    return 0


if __name__ == "__main__":
    sys.exit(main())
