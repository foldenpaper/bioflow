"""Fast 1-second read-only workspace and project overview for BioFlow."""
from __future__ import annotations

import csv
import importlib.util
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import yaml

from . import __version__, colab_monitor, decisions, drive_sync, edits, library, notebook as nb
from .project import ROOT, _is_project_dir, default_base, list_subtopics, program_of, read_meta, resolve_topic, topic_id

_LIGHT_PACKAGES = ("pandas", "numpy", "matplotlib", "scipy", "anndata", "decoupler", "pydeseq2")
_SCRIPT_EXTS = (".py", ".R", ".r", ".sh")
_FIG_NUM_RE = re.compile(r"^Figure(\d+)", re.IGNORECASE)


def resolve_project(target: str | Path, base: Path | None = None) -> Path:
    """Resolve a project/topic name, `<prog>/<slug>`, or path under `base`."""
    eff_base = Path(base) if base is not None else default_base()
    raw = str(target or "").strip()
    if not raw:
        raise FileNotFoundError("empty project target")

    p = Path(raw)
    if p.exists() and _is_project_dir(p):
        return p

    if eff_base.is_dir():
        direct = eff_base / raw
        if direct.exists() and _is_project_dir(direct):
            return direct
        if "/" in raw:
            try:
                rp = resolve_topic(eff_base, raw)
                if _is_project_dir(rp):
                    return rp
            except ValueError:
                pass
        topics = nb.all_topics(eff_base)
        exact = [t for t in topics if raw in (topic_id(t), t.name)]
        if len(exact) == 1:
            return exact[0]
        low = raw.lower()
        partial = [t for t in topics if low in topic_id(t).lower() or low in t.name.lower()]
        if len(partial) == 1:
            return partial[0]
        avail = ", ".join(topic_id(t) for t in topics) or "(none)"
        if len(partial) > 1:
            cands = ", ".join(topic_id(t) for t in partial)
            raise FileNotFoundError(f"ambiguous project {raw!r} (matches: {cands})")
        raise FileNotFoundError(f"project {raw!r} not found under {eff_base} (available: {avail})")

    raise FileNotFoundError(f"project {raw!r} not found (projects dir missing: {eff_base})")


def _scandir_files(d: Path, *, exts: tuple[str, ...] | None = None) -> list[os.DirEntry]:
    if not d.is_dir():
        return []
    try:
        with os.scandir(d) as it:
            rows = [
                e for e in it
                if e.is_file(follow_symlinks=False)
                and not e.name.startswith(".")
                and (exts is None or e.name.endswith(exts))
            ]
    except OSError:
        return []
    return sorted(rows, key=lambda e: e.name)


def _scandir_subdirs(d: Path) -> list[Path]:
    if not d.is_dir():
        return []
    try:
        with os.scandir(d) as it:
            return sorted(
                (Path(e.path) for e in it if e.is_dir(follow_symlinks=False) and not e.name.startswith((".", "_"))),
                key=lambda p: p.name,
            )
    except OSError:
        return []


def _colab_info(*, live_colab: bool = False) -> dict:
    named = colab_monitor._named_sessions()
    info: dict = {
        "cli_available": bool(colab_monitor.colab_bin()),
        "named_sessions": sorted(named.keys()) if isinstance(named, dict) else [],
        "live_sessions": None,
    }
    if live_colab:
        exe = colab_monitor.colab_bin()
        if not exe:
            info["live_sessions"] = []
            info["live_error"] = "colab CLI not found"
        else:
            try:
                r = subprocess.run(
                    [exe, "sessions"],
                    stdin=subprocess.DEVNULL,
                    capture_output=True,
                    text=True,
                    encoding="utf-8",
                    errors="replace",
                    timeout=8,
                )
                live: list[dict] = []
                for line in ((r.stdout or "") + "\n" + (r.stderr or "")).splitlines():
                    m = colab_monitor._LINE.match(line.strip())
                    if m:
                        live.append({
                            "name": m.group("name"),
                            "endpoint": m.group("endpoint"),
                            "hardware": m.group("hw").strip(),
                            "variant": m.group("variant").strip(),
                        })
                info["live_sessions"] = live
            except (subprocess.SubprocessError, OSError) as exc:
                info["live_sessions"] = []
                info["live_error"] = str(exc)
    return info


def _local_env(base: Path, *, live_colab: bool = False) -> dict:
    from . import cloud
    pkgs = {pkg: (importlib.util.find_spec(pkg) is not None) for pkg in _LIGHT_PACKAGES}
    gdrive = drive_sync.check()
    libs = []
    try:
        for res in library.list_resources(base=base):
            gs = res.get("genesets") or {}
            libs.append({
                "id": res.get("id", ""),
                "kind": res.get("kind", ""),
                "title": res.get("title", ""),
                "n_sets": int(gs.get("n_sets") or len(gs.get("sets") or [])),
                "n_genes": int(gs.get("n_unique_genes") or gs.get("n_genes") or 0),
            })
    except Exception:  # noqa: BLE001
        libs = []
    return {
        "version": __version__,
        "repo_root": str(ROOT),
        "projects_base": str(base),
        "python": sys.version.split()[0],
        "light_packages": pkgs,
        "rclone_gdrive": {
            "ok": bool(gdrive.get("ok")),
            "remote": gdrive.get("remote", "gdrive"),
            "root": gdrive.get("root", "bioflow_projects"),
            "why": gdrive.get("why", ""),
        },
        "library": libs,
        "colab": _colab_info(live_colab=live_colab),
        "cloud_sync": cloud.summary(base),
    }


def _progress_counts(prog: dict) -> tuple[int, int]:
    rows = [r for rs in (prog.get("datasets") or {}).values() for r in rs if r.get("status") != "skip"]
    done = sum(1 for r in rows if r.get("status") == "done")
    return done, len(rows)


def _plan_status(proj: Path) -> str:
    pf = proj / "plan.yaml"
    if not pf.is_file():
        return "-"
    try:
        raw = yaml.safe_load(pf.read_text(encoding="utf-8")) or {}
        return str(raw.get("status") or "-")
    except (OSError, yaml.YAMLError):
        return "-"


def _script_summary(path: Path) -> str:
    try:
        lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()[:20]
    except OSError:
        return ""
    for line in lines:
        s = line.strip()
        if not s or s.startswith("#!") or s.startswith("set "):
            continue
        if s.startswith(('"""', "'''")):
            txt = s.strip("\"'").strip()
            if txt:
                return txt[:100]
            continue
        if s.startswith("#"):
            txt = s.lstrip("#").strip()
            if txt:
                return txt[:100]
            continue
        break
    return ""


def overview(base=None, *, live_colab: bool = False) -> dict:
    """Fast read-only workspace snapshot across all projects and sub-topics."""
    eff_base = Path(base) if base is not None else default_base()
    projects: list[dict] = []
    if eff_base.is_dir():
        for proj in nb.all_topics(eff_base):
            tid = topic_id(proj)
            meta = read_meta(proj)
            datasets = nb.read_datasets(proj)
            prog = nb.read_progress(proj)
            done, total = _progress_counts(prog)
            pct = round(100 * done / total) if total else 0
            todos = nb.read_todos(proj)
            todo_open = sum(1 for t in todos if not t.get("done"))
            unread_cnt = len(edits.unread(proj))
            decs = decisions.load(proj)
            pending_asks = sum(1 for d in decs if d.get("level") == "ask" and d.get("status") == "pending")
            n_figs = len(_scandir_files(proj / "results" / "figures", exts=(".png",)))
            n_scripts = len(_scandir_files(proj / "scripts", exts=_SCRIPT_EXTS))
            projects.append({
                "id": tid,
                "program": program_of(proj).name,
                "topic": meta.get("topic") or tid,
                "plan_status": _plan_status(proj),
                "n_datasets": len([d for d in datasets if d.get("status") != "excluded"]),
                "steps_done": done,
                "steps_total": total,
                "pct": pct,
                "todo_open": todo_open,
                "unread_edits": unread_cnt,
                "pending_asks": pending_asks,
                "n_figures": n_figs,
                "n_scripts": n_scripts,
                "review": _review(proj),
            })
    return {
        "env": _local_env(eff_base, live_colab=live_colab),
        "projects": projects,
    }


def _scan_tables(proj: Path) -> dict[str, dict]:
    tdir = proj / "results" / "tables"
    out: dict[str, dict] = {}
    if not tdir.is_dir():
        return out
    for ds_dir in _scandir_subdirs(tdir):
        files = [e.name for e in _scandir_files(ds_dir)]
        de_files = [f for f in files if f.startswith("de_") and f.endswith(".csv") and f != "de_contrasts_summary.csv"]
        gsea_files = [f for f in files if f.startswith("gsea_") and "summary" in f and f.endswith(".csv")]
        contrasts: list[dict] = []
        summary_f = ds_dir / "de_contrasts_summary.csv"
        if summary_f.is_file():
            try:
                with summary_f.open("r", encoding="utf-8", newline="") as fh:
                    for row in csv.DictReader(fh):
                        contrasts.append({
                            "comparison": row.get("comparison", ""),
                            "n_treated": row.get("n_treated", ""),
                            "n_reference": row.get("n_reference", ""),
                            "design": row.get("design", ""),
                            "genes_tested": row.get("genes_tested", ""),
                            "n_padj_lt_005": row.get("n_padj_lt_005", ""),
                        })
            except (OSError, csv.Error):
                contrasts = []
        out[ds_dir.name] = {
            "files": files,
            "de_files": de_files,
            "gsea_summaries": gsea_files,
            "de_contrasts_summary": contrasts,
        }
    return out


def _scan_figures(proj: Path) -> tuple[list[dict], str]:
    fdir = proj / "results" / "figures"
    figs: list[dict] = []
    max_num = 0
    for entry in _scandir_files(fdir, exts=(".png",)):
        stem = Path(entry.name).stem
        m = _FIG_NUM_RE.match(stem)
        if m:
            max_num = max(max_num, int(m.group(1)))
        chk_f = fdir / f"{stem}.check.json"
        ok = None
        style_v = None
        n_issues = None
        if chk_f.is_file():
            try:
                chk = json.loads(chk_f.read_text(encoding="utf-8"))
                ok = chk.get("ok")
                style_v = chk.get("style_version")
                n_issues = len(chk.get("issues") or [])
            except (OSError, ValueError):
                pass
        figs.append({
            "name": stem,
            "ok": ok,
            "style_version": style_v,
            "n_issues": n_issues,
        })
    next_hint = f"Figure{max_num + 1:02d}"
    return figs, next_hint


def _review(proj: Path) -> dict | None:
    """Verdict of the latest `bioflow review` (results/review/latest.json), without its items."""
    f = proj / "results" / "review" / "latest.json"
    if not f.is_file():
        return None
    try:
        d = json.loads(f.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return {"verdict": d.get("verdict"), "time": d.get("time"), "counts": d.get("counts"),
            "reconciled": d.get("reconciled")}


def _latest_run(proj: Path) -> dict | None:
    rdir = proj / "results" / "runs"
    if not rdir.is_dir():
        return None
    subdirs = _scandir_subdirs(rdir)
    if not subdirs:
        return None
    newest = subdirs[-1]
    rj = newest / "run.json"
    if not rj.is_file():
        return {"id": newest.name}
    try:
        d = json.loads(rj.read_text(encoding="utf-8"))
        return {
            "id": d.get("id") or newest.name,
            "status": d.get("status"),
            "started": d.get("started"),
            "runtime_min": d.get("runtime_min"),
            "accelerator": (d.get("env") or {}).get("accelerator"),
        }
    except (OSError, ValueError):
        return {"id": newest.name}


def project_status(target, base=None, *, live_colab: bool = False) -> dict:
    """Fast read-only deep snapshot of one project or sub-topic."""
    eff_base = Path(base) if base is not None else default_base()
    proj = resolve_project(target, eff_base)
    prog_root = program_of(proj)
    meta = read_meta(proj)
    unread_list = edits.unread(proj)
    todos = nb.read_todos(proj)
    open_todos = sorted([t for t in todos if not t.get("done")], key=lambda t: (not t.get("important"), t.get("line", 0)))
    decs = decisions.load(proj)
    pending_asks = [
        {"key": d.get("key"), "title": d.get("title"), "recommended": d.get("recommended")}
        for d in decs if d.get("level") == "ask" and d.get("status") == "pending"
    ]
    unseen_notices = sum(1 for d in decs if d.get("level") == "notify" and not d.get("seen"))

    datasets = [
        {
            "id": d.get("id", ""),
            "modality": d.get("modality", ""),
            "organism": d.get("organism", ""),
            "samples": d.get("samples", ""),
            "status": d.get("status", ""),
        }
        for d in nb.read_datasets(proj)
    ]
    prog = nb.read_progress(proj)
    progress_compact = {
        ds: [
            {
                "step": r.get("step", ""),
                "label": r.get("label", ""),
                "status": r.get("status", ""),
                "method": r.get("method", ""),
                "note": r.get("note", ""),
            }
            for r in rows
        ]
        for ds, rows in (prog.get("datasets") or {}).items()
    }

    figures, next_hint = _scan_figures(proj)
    proc_entries = _scandir_files(proj / "data" / "processed")
    processed = [
        {"name": e.name, "size_mb": round(e.stat(follow_symlinks=False).st_size / (1024 * 1024), 2)}
        for e in proc_entries[:20]
    ]
    scripts = [
        {"name": e.name, "summary": _script_summary(Path(e.path))}
        for e in _scandir_files(proj / "scripts", exts=_SCRIPT_EXTS)
    ]
    pal_f = proj / "palette_lock.json"
    palette_keys: dict[str, int] = {}
    if pal_f.is_file():
        try:
            pal_obj = json.loads(pal_f.read_text(encoding="utf-8"))
            if isinstance(pal_obj, dict):
                palette_keys = {str(k): len(v) if hasattr(v, "__len__") else 1 for k, v in pal_obj.items()}
        except (OSError, ValueError):
            palette_keys = {}

    from . import archive as _ar
    arch = _ar.list_archives(proj)
    return {
        "id": topic_id(proj),
        "path": str(proj),
        "program": prog_root.name,
        "topic": meta.get("topic") or topic_id(proj),
        "plan_status": _plan_status(proj),
        "subtopics": [s.name for s in list_subtopics(proj)] if proj == prog_root else [],
        "unread_edits": {
            "count": len(unread_list),
            "latest": [
                {"n": e.get("n"), "at": e.get("at"), "item": e.get("item"), "after": str(e.get("after", ""))[:100]}
                for e in unread_list[-5:]
            ],
        },
        "todos": {
            "open": len(open_todos),
            "done": sum(1 for t in todos if t.get("done")),
            "open_items": [
                {"text": t.get("text", ""), "important": bool(t.get("important")), "due": t.get("due", "")}
                for t in open_todos[:10]
            ],
        },
        "decisions": {
            "pending_asks": pending_asks,
            "unseen_notices": unseen_notices,
        },
        "datasets": datasets,
        "progress": progress_compact,
        "tables": _scan_tables(proj),
        "figures": figures,
        "archive": {
            "n_bundles": arch["n_bundles"],
            "n_items": arch["n_items"],
            "n_figures": arch["n_figures"],
            "n_tables": arch["n_tables"],
            "n_plot_data": arch["n_plot_data"],
            "bundles": [b["id"] for b in arch["bundles"]],
        },
        "next_figure_hint": next_hint,
        "processed": processed,
        "scripts": scripts,
        "palette_lock": palette_keys,
        "latest_run": _latest_run(proj),
        "review": _review(proj),
        "env": _local_env(eff_base, live_colab=live_colab),
    }


def _format_env_lines(env: dict) -> list[str]:
    pkgs = env.get("light_packages") or {}
    have = [k for k, ok in pkgs.items() if ok]
    miss = [k for k, ok in pkgs.items() if not ok]
    rc = env.get("rclone_gdrive") or {}
    cb = env.get("colab") or {}
    libs = env.get("library") or []
    lib_txt = ", ".join(f"{x['id']}({x['n_sets']} sets/{x['n_genes']}g)" for x in libs) or "none"
    colab_txt = f"named={cb.get('named_sessions') or []}"
    if cb.get("live_sessions") is not None:
        live = [f"{x['name']}({x['hardware']})" for x in cb["live_sessions"]]
        colab_txt += f" | live={live}"
    return [
        f"BioFlow {env.get('version')} | Python {env.get('python')} | Base: {env.get('projects_base')}",
        f"Light pkgs: ok=[{', '.join(have)}] missing=[{', '.join(miss)}]",
        f"rclone gdrive: {'OK' if rc.get('ok') else 'NO'} ({rc.get('remote')}:{rc.get('root')}) | Colab: {colab_txt}",
        "跨盘待同步: " + (", ".join((env.get("cloud_sync") or {}).get("pending", {})) or "无"),
        f"Library: {lib_txt}",
    ]


def format_overview(data: dict) -> str:
    lines = _format_env_lines(data.get("env") or {})
    projs = data.get("projects") or []
    lines.append(f"\nProjects ({len(projs)}):")
    if not projs:
        lines.append("  (none)")
    for p in projs:
        flags = []
        if p["unread_edits"]:
            flags.append(f"edits={p['unread_edits']}")
        if p["todo_open"]:
            flags.append(f"todo={p['todo_open']}")
        if p["pending_asks"]:
            flags.append(f"ask={p['pending_asks']}")
        rv = p.get("review") or {}
        if rv.get("verdict") in ("block", "warn"):
            flags.append(f"review={rv['verdict']}")
        flag_s = ("  [" + ", ".join(flags) + "]") if flags else ""
        lines.append(
            f"  {p['id']:<38} {p['pct']:>3}% ({p['steps_done']}/{p['steps_total']}) "
            f"plan={p['plan_status']:<8} figs={p['n_figures']} scripts={p['n_scripts']}{flag_s}  {p['topic']}"
        )
    return "\n".join(lines)


def format_project(data: dict) -> str:
    lines = [
        f"Project: {data['id']} ({data['path']})",
        f"Topic: {data['topic']} | plan={data['plan_status']} | subtopics={data['subtopics'] or '-'}",
        *_format_env_lines(data.get("env") or {}),
    ]

    ue = data["unread_edits"]
    td = data["todos"]
    dc = data["decisions"]
    lines.append(
        f"\nInbox: unread_edits={ue['count']} | open_todos={td['open']} (done={td['done']}) "
        f"| pending_asks={len(dc['pending_asks'])} | unseen_notices={dc['unseen_notices']}"
    )
    for item in td["open_items"]:
        mark = "!" if item["important"] else " "
        lines.append(f"  [ ]{mark} {item['text']}")
    for ask in dc["pending_asks"]:
        lines.append(f"  [ASK] {ask['key']}: {ask['title']} (rec={ask['recommended']})")

    if data["datasets"]:
        lines.append("\nDatasets:")
        for d in data["datasets"]:
            lines.append(f"  - {d['id']} [{d['modality']}, {d['organism']}, n={d['samples']}, status={d['status']}]")

    if data["progress"]:
        lines.append("\nProgress:")
        for ds, rows in data["progress"].items():
            lines.append(f"  [{ds}]")
            for r in rows:
                meth = f" ({r['method']})" if r["method"] else ""
                note = f" — {r['note']}" if r["note"] else ""
                lines.append(f"    {r['step']} {r['label']}: {r['status']}{meth}{note}")

    if data["tables"]:
        lines.append("\nTables:")
        for ds, tb in data["tables"].items():
            lines.append(f"  [{ds}] {len(tb['files'])} file(s): de={len(tb['de_files'])}, gsea_summary={tb['gsea_summaries']}")
            for c in tb["de_contrasts_summary"]:
                lines.append(
                    f"    * {c['comparison']} ({c['n_treated']} vs {c['n_reference']}, {c['design']}) "
                    f"tested={c['genes_tested']} padj<0.05={c['n_padj_lt_005']}"
                )

    rv = data.get("review")
    if rv:
        c = rv.get("counts") or {}
        lines.append(f"\nReview: {rv.get('verdict')} (block={c.get('block', 0)} warn={c.get('warn', 0)}) "
                     f"at {rv.get('time')} — `bioflow review {data['id']}` for details")

    figs = data["figures"]
    lines.append(f"\nFigures ({len(figs)}, next={data['next_figure_hint']}):")
    for f in figs:
        chk = f"ok={f['ok']} v{f['style_version']} issues={f['n_issues']}" if f["ok"] is not None else "no check"
        lines.append(f"  - {f['name']} ({chk})")

    arch = data.get("archive") or {}
    if arch.get("n_items"):
        lines.append(
            f"\nArchived: {arch['n_bundles']} bundle(s) ({', '.join(arch.get('bundles') or [])}) · "
            f"figs={arch.get('n_figures', 0)} tables={arch.get('n_tables', 0)} plot_data={arch.get('n_plot_data', 0)}"
        )

    if data["scripts"]:
        lines.append(f"\nScripts ({len(data['scripts'])}):")
        for s in data["scripts"]:
            desc = f": {s['summary']}" if s["summary"] else ""
            lines.append(f"  - {s['name']}{desc}")

    if data["processed"]:
        lines.append("\nProcessed:")
        lines.append("  " + ", ".join(f"{x['name']} ({x['size_mb']} MB)" for x in data["processed"]))

    if data["palette_lock"]:
        lines.append("\nPalette lock: " + ", ".join(f"{k}({v})" for k, v in data["palette_lock"].items()))

    if data["latest_run"]:
        lr = data["latest_run"]
        lines.append(
            f"\nLatest run: {lr.get('id')} status={lr.get('status')} "
            f"runtime={lr.get('runtime_min')}m accel={lr.get('accelerator')}"
        )

    return "\n".join(lines)
