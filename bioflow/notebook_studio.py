"""Notebook Studio: table inspection, gene lookup, palette editing, plan updates and guarded redraw."""

from __future__ import annotations

import json
import keyword
import re
import tempfile
from pathlib import Path
from threading import RLock

import pandas as pd
import yaml

from . import bench, edits, figure_review, figures, methods, plan, rules

ROOT = Path(__file__).resolve().parent.parent
WRITE_LOCK = RLock()

_PADJ_COLS = ("padj", "FDR", "qvalue", "adj.P.Val")
_LFC_COLS = ("log2FoldChange", "log2FC", "logFC", "effect")


def safe_path(project, relative) -> Path:
    project = Path(project).resolve()
    rel = Path(relative)
    path = project / rel
    if rel.is_absolute() or ".." in rel.parts or path.is_symlink() or path.resolve() != path:
        raise ValueError("invalid project path")
    return path


def table_path(project, name: str) -> Path:
    if not name or "\\" in name or Path(name).is_absolute() or ".." in Path(name).parts:
        raise ValueError("invalid table path")
    path = safe_path(project, Path("results/tables") / name)
    if path.suffix.lower() not in (".csv", ".tsv") or not path.is_file():
        raise ValueError("unknown table")
    return path


def tables(project) -> list[str]:
    folder = safe_path(project, "results/tables")
    if not folder.is_dir():
        return []
    return sorted(
        p.relative_to(folder).as_posix()
        for p in folder.rglob("*")
        if not p.is_symlink() and p.suffix.lower() in (".csv", ".tsv") and p.is_file() and p == p.resolve()
    )


def _rows(frame: pd.DataFrame) -> list[dict]:
    return json.loads(frame.to_json(orient="records"))


def _read_table(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t" if path.suffix.lower() == ".tsv" else ",", encoding="utf-8-sig")


def table(project, query: dict) -> dict:
    path = table_path(project, query.get("path", ""))
    df = _read_table(path)
    has_padj = any(c in df.columns for c in _PADJ_COLS)
    has_lfc = any(c in df.columns for c in _LFC_COLS)
    if query.get("q"):
        match = df.astype(str).apply(lambda c: c.str.contains(str(query["q"]), case=False, regex=False))
        df = df.loc[match.any(axis=1)]
    for param, candidates, label in (
        ("padj_max", _PADJ_COLS, "padj"),
        ("lfc_min", _LFC_COLS, "log2FoldChange"),
    ):
        if query.get(param) not in (None, ""):
            col = next((c for c in candidates if c in df.columns), None)
            if col is None:
                raise ValueError(f"missing column {label}")
            v = pd.to_numeric(df[col], errors="coerce")
            thr = float(query[param])
            df = df[v.le(thr) if param == "padj_max" else v.abs().ge(thr)]
    if query.get("sort"):
        scol = str(query["sort"])
        if scol not in df.columns:
            raise ValueError(f"unknown sort column {scol!r}")
        df = df.sort_values(scol, ascending=query.get("dir") != "desc", kind="stable")
    page = max(1, int(query.get("page", 1)))
    limit = min(500, max(1, int(query.get("limit", 50))))
    return {
        "columns": list(df.columns),
        "has_padj": has_padj,
        "has_lfc": has_lfc,
        "total": len(df),
        "page": page,
        "limit": limit,
        "rows": _rows(df.iloc[(page - 1) * limit : page * limit]),
    }


def gene(project, symbol: str) -> list[dict]:
    sym = str(symbol or "").strip()
    if not sym:
        return []
    rows = []
    for name in tables(project):
        path = table_path(project, name)
        if path.stem != "de" and not path.stem.startswith("de_"):
            continue
        frame = _read_table(path)
        lfc_col = next((c for c in _LFC_COLS if c in frame.columns), None)
        if "gene" not in frame.columns or lfc_col is None:
            continue
        hits = frame[frame["gene"].astype(str).str.casefold() == sym.casefold()]
        for row in _rows(hits):
            if "log2FoldChange" not in row and lfc_col in row:
                row["log2FoldChange"] = row[lfc_col]
            rows.append(dict(row, table=name, dataset=Path(name).parent.as_posix()))
    return rows


def styles() -> dict[str, Path]:
    return figures.available_styles()


def palette(project) -> dict:
    path = safe_path(project, "palette_lock.json")
    return {
        "palette": json.loads(path.read_text(encoding="utf-8")) if path.is_file() else {},
        "figures": figure_review.list_figures(project),
        "styles": list(styles()),
    }


def atomic_write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent, delete=False) as out:
        temp = Path(out.name)
        try:
            out.write(text)
            out.close()
            temp.replace(path)
        finally:
            temp.unlink(missing_ok=True)


def set_palette(project, values) -> dict:
    if not isinstance(values, dict) or any(
        not isinstance(group, dict)
        or any(not isinstance(c, str) or not re.fullmatch(r"#[0-9a-fA-F]{6}", c) for c in group.values())
        for group in values.values()
    ):
        raise ValueError("palette entries must be six-digit hex colors")
    with WRITE_LOCK:
        old = palette(project)["palette"]
        atomic_write(safe_path(project, "palette_lock.json"), json.dumps(values, indent=2, ensure_ascii=False))
        edits.record(project, "配色", old, values, where="palette_lock.json", by="user")
    return palette(project)


def check_plan(project) -> dict:
    doc = plan.load(project)
    return {"plan": doc, "issues": plan.check(doc, project) if doc else ["plan.yaml not found"]}


def _leading_comments(raw: str) -> str:
    lines = []
    for line in raw.splitlines():
        if line.startswith("#") or (not line.strip() and lines):
            lines.append(line)
        else:
            break
    return ("\n".join(lines).rstrip() + "\n") if lines else ""


def update_plan(project, req: dict) -> dict:
    with WRITE_LOCK:
        path = safe_path(project, "plan.yaml")
        raw_old = path.read_text(encoding="utf-8") if path.is_file() else ""
        doc = plan.load(project)
        if not isinstance(doc, dict) or not isinstance(doc.get("datasets"), list):
            raise ValueError("plan.yaml has no datasets")
        d = next((x for x in doc["datasets"] if x.get("id") == req.get("dataset")), None)
        if d is None:
            raise ValueError("unknown dataset")
        params = d.get("params") if isinstance(d.get("params"), dict) else {}
        d["params"] = params
        cond_key = (d.get("contrast") or {}).get("key", "condition")
        if "contrast" in req and req["contrast"] is not None:
            c = req["contrast"]
            if (
                not isinstance(c, dict)
                or not {"treated", "reference"} <= c.keys()
                or not str(c.get("treated") or "").strip()
                or not str(c.get("reference") or "").strip()
                or c["treated"] == "TODO"
                or c["reference"] == "TODO"
                or c["treated"] == c["reference"]
            ):
                raise ValueError("select different non-empty treated and reference groups")
            d["contrast"] = {
                **(d.get("contrast") or {}),
                "treated": str(c["treated"]).strip(),
                "reference": str(c["reference"]).strip(),
            }
        if "covariates" in req:
            names = req["covariates"]
            if not isinstance(names, list) or not all(
                isinstance(x, str)
                and x.isidentifier()
                and not keyword.iskeyword(x)
                and x not in {"sample", cond_key, "C", "I", "Q"}
                for x in names
            ):
                raise ValueError("invalid covariate names")
            de_p = params.get("de") if isinstance(params.get("de"), dict) else {}
            params["de"] = de_p
            de_p["covariates"] = names
        if "markers" in req:
            field = "domains" if d.get("recipe") == "spatial_condition" else "annotation"
            markers = req["markers"]
            if isinstance(markers, str) and markers.startswith(("library:", "lib:")):
                from . import library
                rid, _ = library._parse_ref(markers)
                rdir = library._safe_resource_dir(None, rid)
                if not rdir.is_dir():
                    raise ValueError(f"unknown library resource {rid!r}")
            elif not isinstance(markers, dict):
                raise ValueError("expected a marker dictionary or resource library ID")
            m_p = params.get(field) if isinstance(params.get(field), dict) else {}
            params[field] = m_p
            m_p["markers"] = markers
        if "excluded" in req:
            excl_raw = req["excluded"]
            if not isinstance(excl_raw, list) or not all(isinstance(x, str) for x in excl_raw):
                raise ValueError("excluded must be a list of sample names")
            all_samples = [*(d.get("samples") or []), *d.pop("studio_excluded", [])]
            ids = set(excl_raw)
            if not ids <= {str(s["sample"]) for s in all_samples}:
                raise ValueError("unknown excluded sample")
            for s in all_samples:
                if str(s["sample"]) in ids:
                    s["excluded"] = True
                else:
                    s.pop("excluded", None)
            d["samples"] = all_samples
            active = [s for s in all_samples if not s.get("excluded")]
            if d.get("modality") and "features" in d and active:
                rows = [{"condition": s["condition"], "batch": s.get("batch")} for s in active]
                feats = rules.features(rows, d["modality"], organism=d.get("organism"))
                d["features"] = {
                    k: feats[k] for k in ("n_samples", "groups", "min_reps", "n_batches", "batch_confounded")
                }
        issues = plan.check(doc, project)
        if doc.get("status") == "approved" and issues:
            raise ValueError("\n".join(issues))
        header = _leading_comments(raw_old)
        body = yaml.safe_dump(doc, sort_keys=False, allow_unicode=True, width=100)
        text = header + body
        atomic_write(path, text)
        edits.record(project, "分析方案", raw_old, text, where="plan.yaml", by="user")
        return {"plan": doc, "issues": issues}


def redraw(project, style: str = "default") -> dict:
    if style not in styles():
        raise ValueError("unknown style preset")
    with WRITE_LOCK:
        rep = figures.redraw_project(project, style=style, version_by="user")
        edits.record(project, "重绘图表", "", f"style={style}", "重绘", where="results/figures", by="user")
        return {**palette(project), "report": rep}


def benchmarks() -> dict:
    return {
        "coverage": bench.coverage(),
        "cards": [
            {"id": c["id"], "status": c["status"], **bench.detail(c)}
            for c in methods.load_cards()
        ],
    }
