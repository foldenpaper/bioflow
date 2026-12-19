# scripts/notebook_data.py —— 给插件视图（BioFlow 笔记本侧栏）准备数据。
# 由 bioflow_mcp.py 用 BioFlow 自己的 Python（.venv）在 BioFlow 仓库里运行，打印一段 JSON：
# 每个课题的问题、步骤进度、等你选的决策、已处理待告知的、没做完的待办、未读修改数。
# 只读：不改任何文件。数据和完整笔记本网页（python -m bioflow notebook）读的是同一批文件。
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import platform_util as pu  # noqa: E402

sys.path.insert(0, os.getcwd())   # 在 BioFlow 仓库里运行：没 pip 安装时也能 import bioflow

from bioflow import notebook as nb
from bioflow.project import ROOT, default_base, resolve_topic


def palettes():
    try:
        return json.loads((ROOT / "style.json").read_text(encoding="utf-8")).get("palettes", {})
    except Exception:  # noqa: BLE001
        return {}


def figures_of(base, tid):
    """课题的图（产出卡片用）：路径、检查是否通过、版本数、没处理的批注数。"""
    try:
        from bioflow import figure_review as fr
        path = resolve_topic(base, tid)
        metas = fr.scan_figures(path)[0]
        fdir = fr.safe_figures_dir(path)
    except Exception:  # noqa: BLE001
        return []
    out = []
    for f in metas[-24:]:
        out.append({"name": f.get("name"), "path": str(fdir / f["name"]) if fdir else None,
                    "check_ok": f.get("check_ok"), "n_issues": f.get("n_issues"),
                    "versions": f.get("n_versions"), "open_comments": f.get("open"), "updated": f.get("updated")})
    return out


def review_of(base, tid):
    """最近一次 `bioflow review` 的结果（results/review/latest.json）：结论、计数、前 30 条。"""
    try:
        path = resolve_topic(base, tid)
        d = json.loads((path / "results" / "review" / "latest.json").read_text(encoding="utf-8"))
    except Exception:  # noqa: BLE001
        return None
    return {"verdict": d.get("verdict"), "time": d.get("time"), "counts": d.get("counts") or {},
            "reconciled": d.get("reconciled"), "sections": d.get("sections") or {},
            "items": (d.get("groups") or d.get("items") or [])[:30], "errors": d.get("errors") or []}


def slim(p):
    dec = p.get("decisions") or []
    ask = [d for d in dec if d.get("level") == "ask" and d.get("status") == "pending"]
    notes = [d for d in dec if d.get("level") == "notify" and not d.get("seen")]
    keep = ("key", "title", "detail", "dataset", "step", "options", "recommended", "level")
    steps = {ds: [{"step": r["step"], "label": r["label"], "status": r["status"], "method": r.get("method", ""),
                       "updated": r.get("updated", ""), "note": r.get("note", "")}
                  for r in rows] for ds, rows in (p.get("progress") or {}).get("datasets", {}).items()}
    todos = sorted([t for t in p.get("todos") or [] if not t["done"]], key=lambda t: (not t["important"], t["due"] or "9"))
    return {
        "name": p["name"], "program": p["program"], "kind": p["kind"], "topic": p["topic"],
        "status": p.get("status", ""), "plan_status": (p.get("plan") or {}).get("status"),
        "stats": p.get("stats", {}), "updated": p.get("updated", ""),
        "steps": steps,
        "ask": [{k: d.get(k) for k in keep} for d in ask],
        "notices": [{k: d.get(k) for k in keep} for d in notes][:20],
        "todos": [{k: t[k] for k in ("text", "due", "important")} for t in todos][:30],
        "unread_edits": sum(1 for e in p.get("edits") or [] if e.get("unread")),
        "figures": len(p.get("figures") or []), "has_report": p.get("has_report", False),
        "paper": bool(p.get("paper")),
        "hypothesis": (p.get("plan") or {}).get("hypothesis"),
        "plan_steps": [{"id": d.get("id"), "steps": [{"step": st.get("step"), "card": st.get("card")} for st in d.get("steps") or []]}
                       for d in (p.get("plan") or {}).get("datasets") or []],
        "log": ((p.get("progress") or {}).get("log") or [])[:30],
        "runs": [{k: r.get(k) for k in ("id", "kind", "status", "started", "runtime_min", "quick", "datasets", "colab")}
                 for r in (p.get("runs") or [])[:5]],
    }


def main():
    pu.ensure_utf8_stdio()
    base = default_base()
    snap = nb.snapshot(base)
    out = {
        "base": str(base), "generated": snap.get("generated"), "version": snap.get("version"),
        "programs": [{"name": g.get("name"), "topic": g.get("topic")} for g in snap.get("programs") or []],
        "topics": [dict(slim(p), fig_list=figures_of(base, p["name"]), review=review_of(base, p["name"]))
                   for p in snap.get("projects") or []],
        "palettes": palettes(),
    }
    json.dump(out, sys.stdout, ensure_ascii=False, default=str)


if __name__ == "__main__":
    main()
