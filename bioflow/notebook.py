"""Project notebook: plain-text files per topic that every agent (and the user) can edit.

<project>/datasets.yaml   dataset ledger (one entry per dataset)
<project>/progress.md     per-dataset step tables + a run log; methods.run() updates it
<project>/todo.md         markdown checkboxes: "- [ ] text  @2026-12-01  !"

The text files are the source of truth. The web view (bioflow.notebook_server) only
reads them and writes small edits back, so nothing is lost if the view is never opened.
"""
from __future__ import annotations

import json
import os
import re
import shutil
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

import yaml

# (key, label). The key prefix (two digits) is what progress.md rows are matched on.
STEPS = [
    ("00_data", "数据获取"),
    ("01_qc_preprocessing", "质控预处理"),
    ("02_integration", "整合去批次"),
    ("03_annotation", "聚类注释"),
    ("04_differential", "差异分析"),
    ("05_cell_communication", "细胞通讯"),
    ("06_spatial_domain", "空间域"),
    ("07_spatial_deconvolution", "空间去卷积"),
    ("08_trajectory", "轨迹"),
    ("11_enrichment", "通路富集"),
    ("12_composition", "细胞组成"),
    ("13_targets", "候选靶点"),
    ("15_spatial_genes", "空间可变基因"),
    ("16_subtyping", "分子分型"),
    ("17_phenotype_link", "表型关联细胞"),
    ("18_multigroup", "三组比较"),
    ("19_network", "蛋白互作网络"),
    ("14_survival", "生存分析"),
    ("23_multiomics", "多组学整合"),
    ("24_docking", "分子对接"),
    ("09_figures", "出图"),
    ("10_report", "报告"),
]
STEP_LABEL = dict(STEPS)
STEP_BY_NUM = {k[:2]: k for k, _ in STEPS}
STEP_STATUS = ["todo", "running", "waiting", "done", "failed", "skip"]
DATASET_STATUS = ["candidate", "downloaded", "analyzing", "done", "excluded"]
REPORT_EXPORT_FORMATS = ("docx", "pdf", "html")
REPORT_DOWNLOAD_FORMATS = ("md", "docx", "pdf", "html")

# Default steps shown for a new dataset, by modality.
DEFAULT_STEPS = {
    "spatial": ["00_data", "01_qc_preprocessing", "03_annotation", "06_spatial_domain",
                "07_spatial_deconvolution", "09_figures", "10_report"],
    "bulk": ["00_data", "01_qc_preprocessing", "04_differential", "11_enrichment", "12_composition",
             "09_figures", "10_report"],
}
SC_STEPS = ["00_data", "01_qc_preprocessing", "02_integration", "03_annotation",
            "04_differential", "05_cell_communication", "09_figures", "10_report"]

DATASETS_HEADER = """\
# BioFlow 数据集台账：每个数据集一条，人和 agent 都可以直接改。
# status: candidate 候选 / downloaded 已下载 / analyzing 分析中 / done 已完成 / excluded 排除
# role: 例如 主数据集、验证集、外部队列
"""
PROGRESS_HEADER = """\
# 分析进度

<!-- BioFlow 自动维护：bioflow.methods.run() 每跑完一步就更新对应行，也可以手改。
状态：todo 待做 / running 进行中 / waiting 等你决定 / done 完成 / failed 失败 / skip 不做 -->
"""
TODO_HEADER = "# 待办\n\n<!-- 每行一条：- [ ] 内容  @2026-12-01（截止，可选）  !（重要，可选） -->\n"
FILES = ("datasets.yaml", "progress.md", "todo.md")


# One clock for every machine: a Colab VM runs on UTC, the Mac on local time, and the
# Colab merge compares these stamps. Override with BIOFLOW_TZ.
TZ = os.environ.get("BIOFLOW_TZ", "Asia/Shanghai")


def now() -> str:
    return datetime.now(ZoneInfo(TZ)).strftime("%Y-%m-%d %H:%M")


def _steps_for(modality: str | None) -> list[str]:
    m = (modality or "").lower()
    if "spatial" in m or "visium" in m:
        return DEFAULT_STEPS["spatial"]
    if "bulk" in m:
        return DEFAULT_STEPS["bulk"]
    return SC_STEPS


# ---------------------------------------------------------------- datasets.yaml
def ledger_path(project) -> Path:
    """datasets.yaml of a project; a sub-topic shares its program's ledger."""
    from .project import program_of
    own = Path(project) / "datasets.yaml"
    return own if own.exists() else program_of(project) / "datasets.yaml"


def read_datasets(project) -> list[dict]:
    f = ledger_path(project)
    if not f.exists():
        return []
    data = yaml.safe_load(f.read_text(encoding="utf-8")) or {}
    items = data.get("datasets", data) if isinstance(data, dict) else data
    return [d for d in (items or []) if isinstance(d, dict) and d.get("id")]


def write_datasets(project, items: list[dict]) -> Path:
    f = ledger_path(project)
    body = yaml.safe_dump({"datasets": items}, allow_unicode=True, sort_keys=False, width=100)
    f.write_text(DATASETS_HEADER + "\n" + body, encoding="utf-8")
    return f


def upsert_dataset(project, id: str, **fields) -> dict:
    items = read_datasets(project)
    for d in items:
        if str(d["id"]) == str(id):
            d.update({k: v for k, v in fields.items() if v is not None})
            break
    else:
        d = {"id": id, "title": "", "modality": "", "organism": "", "samples": None,
             "design": "", "source": "", "url": "", "role": "", "status": "candidate",
             "notes": ""}
        d.update({k: v for k, v in fields.items() if v is not None})
        items.append(d)
    write_datasets(project, items)
    return d


# ---------------------------------------------------------------- progress.md
_ROW = re.compile(r"^\|(.+)\|\s*$")


def read_progress(project) -> dict:
    """{'datasets': {id: [{step,label,status,method,updated,note}]}, 'log': [str]}"""
    f = Path(project) / "progress.md"
    out = {"datasets": {}, "log": []}
    if not f.exists():
        return out
    section = None
    for line in f.read_text(encoding="utf-8").splitlines():
        if line.startswith("## "):
            name = line[3:].strip()
            section = "__log__" if name in ("日志", "Log") else name
            if section != "__log__":
                out["datasets"].setdefault(section, [])
            continue
        if section == "__log__":
            if line.startswith("- "):
                out["log"].append(line[2:].strip())
            continue
        m = _ROW.match(line)
        if not (section and m):
            continue
        cells = [c.strip() for c in m.group(1).split("|")]
        num = cells[0][:2]
        if num not in STEP_BY_NUM:
            continue  # header or separator row
        cells += [""] * (5 - len(cells))
        key = STEP_BY_NUM[num]
        status = cells[1].lower() if cells[1].lower() in STEP_STATUS else "todo"
        out["datasets"][section].append({
            "step": key, "label": cells[0][2:].strip() or STEP_LABEL[key], "status": status,
            "method": cells[2], "updated": cells[3], "note": cells[4]})
    return out


def write_progress(project, prog: dict) -> Path:
    lines = [PROGRESS_HEADER]
    for ds, rows in prog["datasets"].items():
        lines += [f"## {ds}", "", "| 步骤 | 状态 | 方法 | 更新 | 备注 |", "|---|---|---|---|---|"]
        order = {k: i for i, (k, _) in enumerate(STEPS)}
        for r in sorted(rows, key=lambda r: order.get(r["step"], 99)):
            esc = lambda s: str(s or "").replace("|", "/").replace("\n", " ")
            lines.append(f"| {r['step'][:2]} {esc(r['label'])} | {r['status']} | {esc(r['method'])} "
                         f"| {esc(r['updated'])} | {esc(r['note'])} |")
        lines.append("")
    lines += ["## 日志", ""] + [f"- {e}" for e in prog["log"][:200]] + [""]
    f = Path(project) / "progress.md"
    f.write_text("\n".join(lines), encoding="utf-8")
    return f


def ensure_dataset_steps(prog: dict, dataset: str, modality: str | None = None) -> list[dict]:
    rows = prog["datasets"].setdefault(dataset, [])
    if not rows:
        rows += [{"step": k, "label": STEP_LABEL[k], "status": "todo", "method": "",
                  "updated": "", "note": ""} for k in _steps_for(modality)]
    return rows


def log(project, message: str) -> None:
    prog = read_progress(project)
    prog["log"].insert(0, f"{now()} · {message}")
    write_progress(project, prog)


def set_step(project, dataset: str, step: str, status: str, method: str | None = None,
             note: str | None = None, append_method: bool = True, keep_note: bool = False) -> dict:
    """Mark one step of one dataset. step: key ('03_annotation') or its two digits ('03')."""
    step = STEP_BY_NUM.get(str(step)[:2], step)
    if step not in STEP_LABEL:
        raise ValueError(f"unknown step {step!r}; one of {list(STEP_LABEL)}")
    if status not in STEP_STATUS:
        raise ValueError(f"status must be one of {STEP_STATUS}")
    project = Path(project)
    ds = next((d for d in read_datasets(project) if str(d["id"]) == str(dataset)), {})
    prog = read_progress(project)
    rows = ensure_dataset_steps(prog, dataset, ds.get("modality"))
    row = next((r for r in rows if r["step"] == step), None)
    if row is None:
        row = {"step": step, "label": STEP_LABEL[step], "status": "todo", "method": "",
               "updated": "", "note": ""}
        rows.append(row)
    row["status"] = status
    if method:
        have = [m.strip() for m in row["method"].split(",") if m.strip()]
        if not append_method:
            have = []
        if method not in have:
            have.append(method)
        row["method"] = ", ".join(have)
    if note is not None and not (keep_note and row["note"]):
        row["note"] = note
    row["updated"] = now()
    msg = f"{dataset} · {step[:2]} {row['label']} → {status}"
    prog["log"].insert(0, f"{now()} · {msg}" + (f"（{method}）" if method else "")
                       + (f"：{note}" if note else ""))
    write_progress(project, prog)
    # A dataset with a running/finished step is at least "analyzing".
    if ds and ds.get("status") in ("candidate", "downloaded") and status in ("running", "done"):
        upsert_dataset(project, dataset, status="analyzing")
    return row


def record_method_run(project, card: dict, dataset: str | None, status: str, note: str = "",
                      auto_note: bool = False, params: dict | None = None) -> None:
    """Called by bioflow.methods.run(); never raises (the analysis matters more than the log)."""
    try:
        if project is None:
            return
        project = Path(project)
        if dataset is None:
            ids = [str(d["id"]) for d in read_datasets(project)]
            dataset = ids[0] if len(ids) == 1 else "未指定数据集"
        set_step(project, dataset, card["slot"], status, method=card["id"], note=note,
                 keep_note=auto_note)  # an automatic shape note never replaces a written one
        if params is not None:  # exact settings of this run, shown on the step detail page
            f = project / "results" / "run_params.jsonl"
            f.parent.mkdir(parents=True, exist_ok=True)
            with f.open("a", encoding="utf-8") as fh:
                fh.write(json.dumps({"time": now(), "dataset": dataset, "card": card["id"],
                                     "slot": card["slot"], "status": status, "params": params},
                                    ensure_ascii=False, default=str) + "\n")
    except Exception as e:  # noqa: BLE001
        print(f"[bioflow.notebook] progress not updated: {e}")


# ---------------------------------------------------------------- todo.md
_TODO = re.compile(r"^(\s*)[-*] \[( |x|X)\] (.*)$")


def read_todos(project) -> list[dict]:
    f = Path(project) / "todo.md"
    if not f.exists():
        return []
    out = []
    for i, line in enumerate(f.read_text(encoding="utf-8").splitlines()):
        m = _TODO.match(line)
        if not m:
            continue
        text = m.group(3)
        due = re.search(r"\s@(\d{4}-\d{2}-\d{2})", " " + text)
        important = bool(re.search(r"(^|\s)!(\s|$)", text))
        clean = re.sub(r"\s@\d{4}-\d{2}-\d{2}", "", " " + text)
        clean = re.sub(r"(^|\s)!(?=\s|$)", " ", clean).strip()
        out.append({"line": i, "done": m.group(2) != " ", "text": clean,
                    "due": due.group(1) if due else "", "important": important,
                    "indent": len(m.group(1))})
    return out


def _todo_line(text: str, done=False, due="", important=False) -> str:
    s = f"- [{'x' if done else ' '}] {text.strip()}"
    if due:
        s += f"  @{due}"
    if important:
        s += "  !"
    return s


def add_todo(project, text: str, due: str = "", important: bool = False) -> None:
    f = Path(project) / "todo.md"
    body = f.read_text(encoding="utf-8") if f.exists() else TODO_HEADER
    if not body.endswith("\n"):
        body += "\n"
    f.write_text(body + _todo_line(text, False, due, important) + "\n", encoding="utf-8")


def edit_todo(project, line: int, expect: str, done=None, delete=False, text=None,
              due=None, important=None) -> bool:
    """Change one todo by line number; `expect` (its current text) guards against stale edits."""
    f = Path(project) / "todo.md"
    lines = f.read_text(encoding="utf-8").splitlines()
    cur = {t["line"]: t for t in read_todos(project)}.get(line)
    if cur is None or cur["text"] != expect:
        return False
    if delete:
        del lines[line]
    else:
        lines[line] = " " * cur["indent"] + _todo_line(
            text if text is not None else cur["text"],
            cur["done"] if done is None else done,
            cur["due"] if due is None else due,
            cur["important"] if important is None else important)
    f.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return True


# ---------------------------------------------------------------- project level
def init_notebook(project, datasets: list[dict] | None = None) -> None:
    """Create the three files if missing. `datasets`: optional list of ledger entries."""
    project = Path(project)
    if not ledger_path(project).exists():
        write_datasets(project, datasets or [])
    if not (project / "progress.md").exists():
        prog = {"datasets": {}, "log": [f"{now()} · 建立项目笔记本"]}
        for d in datasets or []:
            if d.get("status") != "excluded" and d.get("role"):
                ensure_dataset_steps(prog, str(d["id"]), d.get("modality"))
        write_progress(project, prog)
    if not (project / "todo.md").exists():
        (project / "todo.md").write_text(TODO_HEADER, encoding="utf-8")


def _mtime(path: Path) -> float | None:
    try:
        return path.stat().st_mtime
    except OSError:
        return None


def _report_files(project) -> dict[str, tuple[Path, float]]:
    """Single-pass scandir of ``report/`` returning ``{name: (path, mtime)}`` without symlink escapes."""
    try:
        proj_root = Path(project).resolve(strict=True)
    except OSError:
        return {}
    rdir = proj_root / "report"
    if rdir.is_symlink() or not rdir.is_dir():
        return {}
    try:
        rdir_res = rdir.resolve(strict=True)
    except OSError:
        return {}
    if rdir_res != rdir:
        return {}
    out: dict[str, tuple[Path, float]] = {}
    try:
        with os.scandir(rdir_res) as it:
            for entry in it:
                try:
                    fp = Path(entry.path)
                    if entry.is_symlink() or fp.is_symlink() or not entry.is_file(follow_symlinks=False):
                        continue
                    mt = entry.stat(follow_symlinks=False).st_mtime
                except OSError:
                    continue
                out[entry.name] = (fp, mt)
    except OSError:
        return {}
    return out


def _gate_mtimes(project: Path) -> list[float]:
    from . import gate as _gate
    gdir = project / "results" / _gate.DIR
    out: list[float] = []
    try:
        with os.scandir(gdir) as it:
            for entry in it:
                if not entry.name.endswith(".json"):
                    continue
                try:
                    out.append(entry.stat().st_mtime)
                except OSError:
                    continue
    except OSError:
        return []
    return out


def _topic_mtime(
    project: Path,
    *,
    report_map: dict[str, tuple[Path, float]] | None = None,
    fig_mtimes: list[float] | None = None,
) -> float:
    from . import edits as _ed, figure_review as _fr
    from .project import program_of

    mtimes: list[float] = []
    for f in (
        *FILES,
        "project.json",
        "decisions.yaml",
        "plan.yaml",
        "import_manifest.json",
        "paper/paper.json",
        "paper/comments.json",
    ):
        mt = _mtime(project / f)
        if mt is not None:
            mtimes.append(mt)
    rmap = report_map if report_map is not None else _report_files(project)
    for rname in ("report.md", "report.draft.md", "report.docx", "report.pdf", "report.html"):
        if rname in rmap:
            mtimes.append(rmap[rname][1])
    for extra in (
        project / "results" / "runs",
        ledger_path(project),
        program_of(project) / _ed.FILE,
        program_of(project) / _ed.READ,
    ):
        mt = _mtime(extra)
        if mt is not None:
            mtimes.append(mt)
    mtimes.extend(_gate_mtimes(project))
    mtimes.extend(fig_mtimes if fig_mtimes is not None else _fr.figures_mtimes(project))
    from . import archive as _ar
    mtimes.extend(_ar.archive_mtimes(project))
    return max(mtimes, default=0)


def summarize(project) -> dict:
    from .project import is_subtopic, program_of, read_meta, topic_id
    project = Path(project)
    meta = read_meta(project)
    datasets = read_datasets(project)
    prog = read_progress(project)
    todos = read_todos(project)
    rows = [r for rs in prog["datasets"].values() for r in rs if r["status"] != "skip"]
    done = sum(r["status"] == "done" for r in rows)
    from . import archive as _ar, decisions as _dc, edits as _ed, figure_review as _fr, gate as _gate
    dec = _dc.load(project)
    gates = _gate.load_all(project)
    report_map = _report_files(project)
    plan = {}
    if (project / "plan.yaml").exists():
        import yaml as _y
        raw = _y.safe_load((project / "plan.yaml").read_text(encoding="utf-8")) or {}
        plan = {"status": raw.get("status"), "hypothesis": raw.get("hypothesis") or [],
                "inherits": raw.get("inherits"),
                "datasets": [{"id": d.get("id"), "modality": d.get("modality"), "contrast": d.get("contrast"),
                              "features": d.get("features"), "steps": d.get("steps") or []}
                             for d in raw.get("datasets", [])]}
    fig_meta, fig_mtimes = _fr.scan_figures(project)
    figs = [f["name"] for f in fig_meta]
    mtime = _topic_mtime(project, report_map=report_map, fig_mtimes=fig_mtimes)
    from . import adhoc as _ad
    sub = is_subtopic(project)
    return {
        "name": topic_id(project),
        "program": topic_id(program_of(project)),
        "kind": "topic" if sub else "main",
        "folder": project.name,
        "topic": meta.get("topic", project.name),
        "derived_from": meta.get("derived_from"),
        "status": meta.get("status", ""),
        "created": meta.get("created", ""),
        "datasets": datasets,
        "progress": prog,
        "todos": todos,
        "figures": figs,
        "figure_meta": fig_meta,
        "archive": _ar.list_archives(project),
        "adhoc": _ad.list_steps(project),
        "has_plan": (project / "plan.md").exists() or (project / "plan.yaml").exists(),
        "decisions": dec,
        "gate": gates,
        "plan": plan,
        "has_report": "report.md" in report_map,
        "report_exports": [ext for ext in REPORT_EXPORT_FORMATS if f"report.{ext}" in report_map],
        "imported": _imported_summary(project),
        "runs": _runs(project),
        "edits": _ed.recent(project),
        "paper": _paper_summary(project),
        "stats": {
            "n_datasets": len([d for d in datasets if d.get("status") != "excluded"]),
            "steps_done": done, "steps_total": len(rows),
            "pct": round(100 * done / len(rows)) if rows else 0,
            "todo_open": sum(not t["done"] for t in todos),
            "todo_done": sum(t["done"] for t in todos),
            "running": sum(r["status"] == "running" for r in rows),
            "failed": sum(r["status"] == "failed" for r in rows),
            "waiting": sum(d.get("level") == "ask" and d.get("status") == "pending" for d in dec),
            "notices": sum(d.get("level") == "notify" and not d.get("seen") for d in dec),
            "gate_block": sum(g.get("status") == "block" for g in gates),
            "gate_warn": sum(g.get("status") == "warn" for g in gates),
        },
        "updated": datetime.fromtimestamp(mtime).strftime("%Y-%m-%d %H:%M") if mtime else "",
        "mtime": mtime,
    }


def _imported_summary(project: Path) -> dict | None:
    f = project / "import_manifest.json"
    if not f.exists():
        return None
    try:
        m = json.loads(f.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    s = m.get("summary") or {}
    return {
        "source_root": m.get("source_root"),
        "baidu_archive": m.get("baidu_archive"),
        "imported_at": m.get("imported_at"),
        "copied_count": s.get("copied_count", 0),
        "pointer_count": s.get("pointer_count", 0),
        "pointer_mb": s.get("pointer_mb", 0),
    }


def _runs(project):
    from . import provenance
    try:
        return provenance.list_runs(project, limit=8)
    except Exception:  # noqa: BLE001
        return []


def _paper_summary(project):
    from . import paper
    try:
        return paper.summary(project)
    except (OSError, ValueError, KeyError):
        return None


def list_projects(base) -> list[Path]:
    """Project folders (programs; a plain project is a program with one topic), directly in base or
    inside group folders (bioflow.locate). Sorted by project ID; an ID found twice is listed twice
    (snapshot() flags it)."""
    from .locate import refresh
    base = Path(base)
    if not base.exists():
        return []
    sc = refresh(base)
    return [base / r for pid in sorted(sc.projects) for r in sc.projects[pid]]


def _main_has_work(program: Path, s: dict) -> bool:
    return bool(s["plan"] or s["progress"]["datasets"] or s["has_report"] or s["figures"])


def _has_main_work_fast(program: Path) -> bool:
    from . import figure_review as _fr
    if (program / "plan.yaml").exists():
        return True
    if read_progress(program)["datasets"]:
        return True
    if _safe_report_file(program, "report.md") is not None:
        return True
    return _fr.has_figures(program)


def program_topics(program) -> list[Path]:
    """The topic folders of a program: its own folder when it holds work of its own (every
    project made before sub-topics existed), then each topics/<slug>."""
    from .project import list_subtopics
    program = Path(program)
    subs = list_subtopics(program)
    return ([program] if not subs or _has_main_work_fast(program) else []) + subs


def all_topics(base) -> list[Path]:
    return [t for p in list_projects(base) for t in program_topics(p)]


def summarize_program(program, topics: list[dict] | None = None) -> dict:
    """The program page: shared question, ledger, processed objects and decisions, its topics."""
    from . import decisions as _dc, edits, shared
    from .project import read_meta, topic_id
    program = Path(program)
    meta = read_meta(program)
    if topics is None:
        topics = [summarize(t) for t in program_topics(program)]
    datasets = read_datasets(program)
    dec = [d for d in _dc.load(program) if _dc.is_shared(d.get("key", ""))]
    st = [t["stats"] for t in topics]
    done, total = sum(s["steps_done"] for s in st), sum(s["steps_total"] for s in st)
    return {
        "name": topic_id(program), "topic": meta.get("topic", program.name), "status": meta.get("status", ""),
        "folder": program.name, "folder_group": (fg := _folder_group(program)),
        "location": f"{fg}/{program.name}" if fg else program.name,
        "group": str(meta.get("group") or "").strip("/ ") or fg,
        "tags": [str(t) for t in meta.get("tags") or [] if str(t).strip()] if isinstance(meta.get("tags"), list) else [],
        "starred": bool(meta.get("starred")), "archived": bool(meta.get("archived")),
        "created": meta.get("created", ""), "topics": [t["name"] for t in topics],
        "datasets": datasets, "shared": shared.index(program), "decisions": dec,
        "edits": edits.recent(program),
        "stats": {"n_topics": len(topics),
                  "n_datasets": len([d for d in datasets if d.get("status") != "excluded"]),
                  "steps_done": done, "steps_total": total, "pct": round(100 * done / total) if total else 0,
                  "todo_open": sum(s["todo_open"] for s in st), "failed": sum(s["failed"] for s in st),
                  "running": sum(s["running"] for s in st),
                  "waiting": sum(s["waiting"] for s in st)},
        "updated": max((t["updated"] for t in topics), default=""),
        "mtime": max((t["mtime"] for t in topics), default=0),
    }


def _folder_group(program: Path) -> str:
    """The group folders a program sits in ('CRLM', 'CRLM/空间'; '' directly in the base)."""
    from .locate import group_of
    from .project import projects_base
    return group_of(projects_base(program), program)


def snapshot(base) -> dict:
    """`projects`: every topic (main topics and sub-topics, id = topic_id); `programs`: the
    big projects grouping them; `groups`: the group folders; `duplicates`: IDs found in more than
    one folder (those programs are left out until fixed)."""
    from .locate import refresh
    from .project import topic_id
    base = Path(base)
    sc = refresh(base) if base.exists() else None
    dups = sc.duplicates() if sc else {}
    projects, programs = [], []
    for pid in sorted(sc.projects) if sc else []:
        if pid in dups:
            continue
        p = base / sc.projects[pid][0]
        ts = [summarize(t) for t in program_topics(p)]
        projects += ts
        programs.append(summarize_program(p, ts))
    projects.sort(key=lambda p: -p["mtime"])
    programs.sort(key=lambda p: -p["mtime"])
    return {"base": str(base), "projects": projects, "programs": programs,
            "groups": sc.used_groups() if sc else [], "duplicates": dups,
            "version": max((p["mtime"] for p in projects), default=0),
            "generated": now()}


def version_mtime(base) -> float:
    """Fast mtime-only version matching ``snapshot(base)["version"]`` without reading content."""
    latest = 0
    for p in list_projects(base):
        for t in program_topics(p):
            mt = _topic_mtime(t)
            if mt > latest:
                latest = mt
    return latest


# ---------------------------------------------------------------- Colab round trip
def merge_progress(src, dst) -> None:
    """Merge src/progress.md into dst/progress.md: per (dataset, step) the newer row wins,
    logs are united. Lets results computed on a Colab VM come back without erasing local edits."""
    a, b = read_progress(dst), read_progress(src)
    for ds, rows in b["datasets"].items():
        mine = {r["step"]: r for r in a["datasets"].setdefault(ds, [])}
        for r in rows:
            cur = mine.get(r["step"])
            if cur is None:
                a["datasets"][ds].append(r)
            elif (r["updated"] or "") > (cur["updated"] or ""):
                cur.update(r)
    seen = set(a["log"])  # keep each side's order within the same minute (sort is stable)
    a["log"] = sorted(a["log"] + [e for e in b["log"] if e not in seen], key=lambda e: e[:16], reverse=True)
    write_progress(dst, a)


def merge_datasets(src, dst) -> None:
    """New datasets from src are added; for known ones only fields empty in dst are filled,
    and status may move forward (candidate -> ... -> done), never back."""
    mine = read_datasets(dst)
    by = {str(d["id"]): d for d in mine}
    rank = {s: i for i, s in enumerate(DATASET_STATUS[:-1])}
    for d in read_datasets(src):
        cur = by.get(str(d["id"]))
        if cur is None:
            mine.append(d)
            continue
        for k, v in d.items():
            if v not in (None, "") and cur.get(k) in (None, ""):
                cur[k] = v
        if rank.get(d.get("status"), -1) > rank.get(cur.get("status"), 99):
            cur["status"] = d["status"]
    write_datasets(dst, mine)


def sync_projects(src_base, dst_base) -> list[str]:
    """Copy projects (and their sub-topics) from src_base (e.g. results unpacked from a Colab VM)
    into dst_base. Everything is copied, except the notebook files, which are merged; todo.md
    stays local."""
    from .locate import locate, read_id
    src_base, dst_base = Path(src_base), Path(dst_base)
    done = []
    for src in sorted(p for p in src_base.iterdir() if p.is_dir() and not p.name.startswith((".", "_"))):
        pid = read_id(src) if (src / "project.json").is_file() else src.name
        # the VM keeps <base>/<id>; on Drive the project may sit in a group folder: write there,
        # never into a fresh flat copy (DuplicateProjectError stops on two copies)
        dst = locate(dst_base, pid, must_exist=False)
        _sync_one(src, dst)
        done.append(pid)
        for t in sorted((src / "topics").iterdir()) if (src / "topics").is_dir() else []:
            if t.is_dir():
                _sync_one(t, dst / "topics" / t.name)
                done.append(f"{pid}/{t.name}")
    return done


def _copy_results_preserving_review(src_res: Path, dst_res: Path) -> None:
    """Copy ``src_res`` into ``dst_res`` while preserving existing local ``figures/review/<stem>/``."""
    from . import figure_review as _fr

    src_review = (src_res / "figures" / _fr.DIR).resolve()
    dst_review = dst_res / "figures" / _fr.DIR

    def _ignore(dirpath: str, names: list[str]) -> list[str]:
        if Path(dirpath).resolve() == src_review:
            return [n for n in names if (dst_review / n).exists()]
        return []

    shutil.copytree(src_res, dst_res, dirs_exist_ok=True, ignore=_ignore)


def _sync_one(src: Path, dst: Path) -> None:
    """One project or topic folder: copy everything, merge the notebook files, keep todo.md."""
    import shutil
    from . import figure_review as _fr

    dst.mkdir(parents=True, exist_ok=True)
    src_figs = src / "results" / "figures"
    incoming_pngs = (
        [p for p in sorted(src_figs.glob("*.png")) if not p.is_symlink() and p.is_file()]
        if src_figs.is_dir() and not src_figs.is_symlink() else []
    )
    for p in incoming_pngs:
        if (dst / "results" / "figures" / p.name).exists():
            try:
                _fr.ensure_baseline(dst, p.stem)
            except Exception as e:  # noqa: BLE001
                print(f"[bioflow.notebook] pre-sync figure baseline skipped ({p.name}): {e}")

    for item in src.iterdir():
        if item.name in FILES or (item.name == "topics" and item.is_dir()):
            continue
        if item.is_dir():
            if item.name == "results":
                _copy_results_preserving_review(item, dst / item.name)
            else:
                shutil.copytree(item, dst / item.name, dirs_exist_ok=True)
        elif not (item.name == "project.json" and (dst / item.name).exists()):
            shutil.copy2(item, dst / item.name)

    for p in incoming_pngs:
        try:
            _fr.snapshot(dst, p.stem, by="colab", note="synced from Colab", clear_request=False)
        except Exception as e:  # noqa: BLE001
            print(f"[bioflow.notebook] post-sync figure snapshot skipped ({p.name}): {e}")

    if (src / "datasets.yaml").exists():
        merge_datasets(src, dst) if (dst / "datasets.yaml").exists() else \
            shutil.copy2(src / "datasets.yaml", dst / "datasets.yaml")
    if (src / "progress.md").exists():
        merge_progress(src, dst) if (dst / "progress.md").exists() else \
            shutil.copy2(src / "progress.md", dst / "progress.md")
    if (src / "todo.md").exists() and not (dst / "todo.md").exists():
        shutil.copy2(src / "todo.md", dst / "todo.md")


# ---------------------------------------------------------------- step detail page
def _read_defaults(code: str):
    """DEFAULTS of a run.py, read with ast (no heavy imports), plus the comment lines under it."""
    import ast
    out, notes = {}, []
    try:
        tree = ast.parse(code)
    except SyntaxError:
        return out, notes
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(getattr(t, "id", "") == "DEFAULTS" for t in node.targets):
            v = node.value
            pairs = ([(k.arg, k.value) for k in v.keywords] if isinstance(v, ast.Call)
                     else [(ast.literal_eval(k), x) for k, x in zip(v.keys, v.values)] if isinstance(v, ast.Dict) else [])
            for k, x in pairs:
                try:
                    out[k] = ast.literal_eval(x)
                except ValueError:
                    out[k] = ast.unparse(x)
            for line in code.splitlines()[node.end_lineno:node.end_lineno + 6]:
                if not line.startswith("#"):
                    break
                notes.append(line.lstrip("# ").rstrip())
    return out, notes


def _table_preview(f: Path, n: int = 8) -> dict:
    import csv
    try:
        with f.open(encoding="utf-8") as fh:
            rows = [r for _, r in zip(range(n + 1), csv.reader(fh))]
    except (OSError, UnicodeDecodeError):
        return {"name": f.name, "rows": []}
    return {"name": f.name, "path": str(f), "rows": rows, "size": f.stat().st_size}


def step_detail(project, dataset: str, step: str) -> dict:
    """Everything behind one cell of the progress matrix: the row, each method card (thresholds,
    when (not) to use, pitfalls, source), the exact parameters of its runs, the code, and the
    result tables the card says it writes."""
    from . import i18n, methods as M
    project = Path(project)
    step = STEP_BY_NUM.get(str(step)[:2], step)
    rows = read_progress(project)["datasets"].get(dataset, [])
    row = next((r for r in rows if r["step"] == step), None) or {"step": step, "label": STEP_LABEL.get(step, step),
                                                                   "status": "todo", "method": "", "updated": "", "note": ""}
    runs = []
    f = project / "results" / "run_params.jsonl"
    if f.exists():
        for line in f.read_text(encoding="utf-8").splitlines():
            try:
                r = json.loads(line)
            except ValueError:
                continue
            if r.get("dataset") == dataset and r.get("slot") == step:
                runs.append(r)
    names = [m.strip() for m in row["method"].split(",") if m.strip()]
    cards = {c["id"]: c for c in M.load_cards() if c.get("slot") == step}
    ids = [n for n in names if n in cards] + [i for i in {r["card"] for r in runs} if i not in names and i in cards]
    out_cards = []
    for cid in ids:
        c = cards[cid]
        code_f = c["_dir"] / ("run.R" if c.get("language") == "r" else "run.py")
        code = code_f.read_text(encoding="utf-8") if code_f.exists() else ""
        defaults, notes = _read_defaults(code)
        last = next((r for r in reversed(runs) if r["card"] == cid), None)
        tdir = project / "results" / "tables" / dataset
        tdir = tdir if tdir.exists() else project / "results" / "tables"
        outs = " ".join(map(str, c.get("outputs") or []))
        tables = [_table_preview(t) for t in sorted(tdir.glob("*.csv"))
                  if t.name in outs or t.stem.split("_")[0] + "_" in outs][:4]
        out_cards.append(i18n.localize_card({
            "id": cid, "title": c.get("title"), "status": c.get("status"), "default": c.get("default", False),
            "when_to_use": c.get("when_to_use"), "when_not_to_use": c.get("when_not_to_use"),
            "pitfalls": c.get("pitfalls") or [], "requires": c.get("requires") or {},
            "inputs": c.get("inputs") or [], "outputs": c.get("outputs") or [], "source": c.get("source") or {},
            "receipts": c.get("receipts") or {}, "benchmark": _bench_detail(c), "defaults": defaults,
            "default_notes": notes,
            "has_preview": (c["_dir"] / "preview.png").is_file(),
            "used": (last or {}).get("params"), "used_time": (last or {}).get("time"),
            "code": code, "code_path": str(code_f.relative_to(M.ROOT)) if code_f.exists() else "",
            "tables": tables,
        }, c))
    others = [n for n in names if n not in cards]
    from . import provenance
    try:
        outputs = provenance.step_outputs(project, dataset, step)
    except Exception:  # noqa: BLE001  never break the page over the provenance log
        outputs = []
    for c in out_cards:
        c["outputs_written"] = [o for o in outputs if o["card"] == c["id"]]
    imported_tables = []
    if not out_cards and (project / "import_manifest.json").exists():
        try:
            man = json.loads((project / "import_manifest.json").read_text(encoding="utf-8"))
        except (OSError, ValueError):
            man = {}
        for rec in man.get("copied") or []:
            if rec.get("role") == "table" and rec.get("step") == step:
                fp = project / rec["target_rel"]
                if fp.suffix.lower() == ".csv" and fp.is_file():
                    imported_tables.append(_table_preview(fp))
            if len(imported_tables) >= 4:
                break
    return {"project": project.name, "dataset": dataset, "row": row, "cards": out_cards,
            "other_methods": others, "runs": runs[-10:], "imported_tables": imported_tables}


def _bench_detail(c: dict) -> dict:
    """A card's benchmark cases and latest scores (bioflow.bench) for the step page."""
    from . import bench, i18n
    try:
        return i18n.localize_bench(bench.detail(c), c)
    except Exception:
        return {"grade": "untested", "cases": []}


def _safe_report_file(project, name: str) -> Path | None:
    """Return resolved report/<name> path only when neither report/ nor target is a symlink."""
    proj_root = Path(project).resolve()
    rdir = proj_root / "report"
    if rdir.is_symlink() or not rdir.is_dir():
        return None
    try:
        rdir_res = rdir.resolve(strict=True)
    except OSError:
        return None
    if rdir_res != rdir:
        return None
    cand = rdir / name
    if cand.is_symlink():
        return None
    try:
        fp = cand.resolve(strict=True)
    except OSError:
        return None
    if fp.parent != rdir_res or not fp.is_file():
        return None
    return fp


def _report_blocks(md_text: str) -> list[str]:
    """Split report Markdown into blocks while preserving fenced code blocks intact."""
    blocks: list[str] = []
    buf: list[str] = []
    fence: tuple[str, int] | None = None

    def flush() -> None:
        if buf:
            blocks.append("\n".join(buf))
            buf.clear()

    for line in md_text.replace("\r", "").split("\n"):
        if fence is not None:
            buf.append(line)
            if re.match(rf"^{re.escape(fence[0])}{{{fence[1]},}}\s*$", line):
                flush()
                fence = None
            continue
        fm = re.match(r"^(`{3,}(?!.*`)|~{3,})", line)
        if fm:
            flush()
            fence = (fm.group(1)[0], len(fm.group(1)))
            buf.append(line)
            continue
        if not line.strip():
            flush()
        elif (
            re.match(r"^#{1,6}\s", line)
            or re.match(r"^!\[[^\]]*\]\([^)]+\)\s*$", line)
            or re.match(r"^<!--\s*(?:AGENT|refs):.*?-->\s*$", line)
        ):
            flush()
            blocks.append(line.strip() if line.lstrip().startswith(("![", "<!--")) else line)
        else:
            buf.append(line)
    flush()
    return blocks


def report_detail(project) -> dict:
    """Structured report payload for the in-notebook report reader."""
    from .project import read_meta, topic_id

    project = Path(project)
    tid = topic_id(project)
    rf = _safe_report_file(project, "report.md")
    exports = [ext for ext in REPORT_EXPORT_FORMATS if _safe_report_file(project, f"report.{ext}") is not None]
    has_pandoc = bool(shutil.which("pandoc"))
    has_draft_alt = _safe_report_file(project, "report.draft.md") is not None
    if rf is None:
        return {
            "project": tid,
            "exists": False,
            "exports": exports,
            "pandoc": has_pandoc,
            "has_draft_alt": has_draft_alt,
        }
    text = rf.read_text(encoding="utf-8")
    blocks = _report_blocks(text)
    title = ""
    headings: list[dict] = []
    for idx, b in enumerate(blocks):
        if "\n" in b:
            continue
        if not title:
            tm = re.match(r"^#\s+(.+)$", b)
            if tm:
                title = tm.group(1).strip()
                continue
        hm = re.match(r"^(#{2,3})\s+(.+)$", b)
        if hm:
            headings.append({"idx": idx, "level": len(hm.group(1)), "text": hm.group(2).strip()})
    if not title:
        title = read_meta(project).get("topic", tid)
    st = rf.stat()
    updated = datetime.fromtimestamp(st.st_mtime, ZoneInfo(TZ)).strftime("%Y-%m-%d %H:%M")
    from . import refs
    try:
        ref_info = refs.summary(project, text)
    except (OSError, ValueError, KeyError):
        ref_info = {"cited": [], "entries": []}
    agent_items = sum(
        len(re.findall(r"<!--\s*AGENT:", b))
        for b in blocks
        if not re.match(r"^(?:`{3,}(?!.*`)|~{3,})", b)
    )
    return {
        "project": tid,
        "exists": True,
        "title": title,
        "updated": updated,
        "bytes": st.st_size,
        "blocks": blocks,
        "headings": headings,
        "agent_items": agent_items,
        "exports": exports,
        "pandoc": has_pandoc,
        "has_draft_alt": has_draft_alt,
        "refs": ref_info,
    }


# ---------------------------------------------------------------- display-only project metadata
_META_CTRL = re.compile(r"[\x00-\x1f\x7f]")


def set_program_meta(program, req: dict) -> dict:
    """Change how a big project is shown, never where it is: `group` (a display group, '' = follow
    the folder), `tags`, `starred`, `archived` in its project.json. Returns the changed fields."""
    program = Path(program)
    f = program / "project.json"
    meta = json.loads(f.read_text(encoding="utf-8")) if f.is_file() else {}
    if not isinstance(meta, dict):
        raise ValueError("project.json is not an object")
    stamp = "id" not in meta
    if stamp:
        from .locate import read_id
        meta = {"id": read_id(program), **meta}  # stamp the ID while we are here
    new = {}
    if "group" in req:
        g = "/".join(x.strip() for x in str(req["group"] or "").replace("\\", "/").split("/") if x.strip())
        if len(g) > 80 or _META_CTRL.search(g) or any(x in (".", "..") for x in g.split("/")):
            raise ValueError("分组名不合法")
        new["group"] = g
    if "tags" in req:
        raw = req["tags"]
        items = raw if isinstance(raw, list) else re.split(r"[,，;；\s]+", str(raw or ""))
        tags = []
        for t in items:
            t = str(t).strip()
            if t and t not in tags:
                if len(t) > 30 or _META_CTRL.search(t):
                    raise ValueError("标签太长或含控制字符")
                tags.append(t)
        if len(tags) > 12:
            raise ValueError("标签最多 12 个")
        new["tags"] = tags
    for k in ("starred", "archived"):
        if k in req:
            new[k] = bool(req[k])
    changed = {}
    for k, v in new.items():
        empty = v in ("", [], False)
        if (meta.get(k) or ("" if k == "group" else [] if k == "tags" else False)) != v:
            changed[k] = v
        if empty:
            meta.pop(k, None)
        else:
            meta[k] = v
    if changed or stamp or not f.is_file():
        tmp = f.with_name(".bioflow-tmp-project.json")
        tmp.write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
        os.replace(tmp, f)
    return changed
