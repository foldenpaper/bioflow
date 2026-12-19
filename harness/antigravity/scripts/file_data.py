# scripts/file_data.py —— 给「文件查看器」准备数据（图、plan.yaml、decisions.yaml）。
# 由 bioflow_mcp.py 用 BioFlow 自己的 Python 在 BioFlow 仓库里运行：
#     python file_data.py <文件名> <字节数> <开头 base64> <结尾 base64>
# Antigravity 只给查看器一个不透露路径的 antigravity-file:// 地址，所以这里在项目目录里按
# 「文件名 + 大小 + 开头和结尾的字节」找到是哪个文件，再读它旁边的检查结果、图注、方案和决策。
# 只读：不改任何文件。打印一段 JSON。
import base64
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import platform_util as pu  # noqa: E402

sys.path.insert(0, os.getcwd())   # 在 BioFlow 仓库里运行：没 pip 安装时也能 import bioflow
from pathlib import Path

import yaml

from bioflow.project import default_base

SKIP = {"data", "plot_data", "scripts", "runs", "tables", "adhoc", "_archive", "review", "literature", "paper"}


TABLES = (".csv", ".tsv")


def find(base: Path, name: str, size: int, head: bytes, tail: bytes):
    hits = []
    skip = SKIP - {"tables", "plot_data"} if name.lower().endswith(TABLES) else SKIP   # 表在 results/tables/ 里
    for root, dirs, files in os.walk(base):
        rel = os.path.relpath(root, base)
        depth = 0 if rel == "." else rel.count(os.sep) + 1
        dirs[:] = [] if depth >= 7 else [d for d in dirs if not d.startswith(".") and d not in skip]
        if name not in files:
            continue
        p = Path(root) / name
        try:
            if p.stat().st_size != size:
                continue
            with open(p, "rb") as f:
                if f.read(len(head)) != head:
                    continue
                if tail:
                    f.seek(max(0, size - len(tail)))
                    if f.read() != tail:
                        continue
        except OSError:
            continue
        hits.append(p)
    return sorted(hits, key=lambda p: p.stat().st_mtime, reverse=True)


def project_id(base: Path, p: Path):
    parts = p.relative_to(base).parts
    if len(parts) >= 3 and parts[1] == "topics":
        return f"{parts[0]}/{parts[2]}"
    return parts[0]


def figure(p: Path):
    out = {"kind": "figure"}
    chk = p.with_suffix(".check.json")
    if chk.exists():
        try:
            c = json.loads(chk.read_text(encoding="utf-8"))
            out["check"] = {"ok": c.get("ok"), "issues": c.get("issues") or [], "panels": c.get("panels") or [],
                            "stale": chk.stat().st_mtime + 5 < p.stat().st_mtime}
        except (OSError, ValueError):
            out["check"] = {"error": "检查结果读不了"}
    cap = p.with_name(p.stem + ".caption.md")
    if cap.exists():
        out["caption"] = cap.read_text(encoding="utf-8")[:4000]
    return out


def plan(p: Path):
    d = yaml.safe_load(p.read_text(encoding="utf-8")) or {}
    ds = []
    for x in d.get("datasets") or []:
        ds.append({
            "id": x.get("id"), "modality": x.get("modality"), "title": x.get("title"),
            "contrast": x.get("contrast"), "n_samples": len(x.get("samples") or []),
            "excluded": len(x.get("excluded") or []),
            "steps": [{"step": s.get("step"), "card": s.get("card"), "why": s.get("why"),
                       "alternatives": [{"card": a.get("card"), "when": a.get("when")} for a in s.get("alternatives") or []]}
                      for s in x.get("steps") or []],
        })
    return {"kind": "plan", "topic": d.get("topic"), "status": d.get("status"), "hypothesis": d.get("hypothesis"),
            "organism": d.get("organism"), "datasets": ds}


def decisions(p: Path):
    items = yaml.safe_load(p.read_text(encoding="utf-8")) or []
    keep = ("key", "time", "level", "status", "dataset", "step", "title", "detail", "options", "recommended", "chosen", "by")
    rows = [{k: d.get(k) for k in keep} for d in items if isinstance(d, dict)]
    order = {"ask": 0, "notify": 1, "auto": 2}
    rows.sort(key=lambda d: (d.get("status") != "pending", order.get(d.get("level"), 3), str(d.get("time") or "")))
    return {"kind": "decisions", "items": rows[:200]}


def main():
    pu.ensure_utf8_stdio()
    name, size = sys.argv[1], int(sys.argv[2])
    head, tail = base64.b64decode(sys.argv[3]), base64.b64decode(sys.argv[4] or "")
    base = default_base()
    hits = find(base, name, size, head, tail)
    if not hits:
        json.dump({"found": False, "base": str(base)}, sys.stdout, ensure_ascii=False)
        return
    p = hits[0]
    out = {"found": True, "base": str(base), "path": str(p), "rel": p.relative_to(base).as_posix(),
           "project": project_id(base, p), "matches": len(hits)}
    try:
        if p.suffix.lower() == ".png":
            out.update(figure(p))
        elif p.suffix.lower() in TABLES:
            out["kind"] = "table"
        elif p.name == "plan.yaml":
            out.update(plan(p))
        elif p.name == "decisions.yaml":
            out.update(decisions(p))
        else:
            out["kind"] = "other"
    except Exception as e:  # noqa: BLE001
        out.update(kind="other", error=str(e))
    json.dump(out, sys.stdout, ensure_ascii=False, default=str)


if __name__ == "__main__":
    main()
