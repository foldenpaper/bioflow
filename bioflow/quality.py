"""Result quality checks after a run, and the record of how many times each comparison was run.

These are plain checks on the files a run wrote; they never rerun anything and never change the plan.
`review` shows them in its "质量" section with a suggested fix; the agent (the engine's own loop) decides
whether to switch to a plan alternative or change a parameter, records that with `bioflow plan method`
or in plan.yaml, and runs again. Every run of a comparison is appended to `results/attempts.jsonl`, and a
comparison run three times or more is listed in the report, so a result found by trying is disclosed.

Replaced `bioflow.reflect` (0.61.0): the automatic retry loop, the "hidden variables" audit and the
recurring-lesson promotion moved to the agent engine.
"""
from __future__ import annotations

import datetime as _dt
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

ATTEMPTS_FILE = "results/attempts.jsonl"
ATTEMPT_DISCLOSURE_THRESHOLD = 3
UNASSIGNED_MAX = 0.30
MIN_SCORE_FLOOR = 0.05
BATCH_CLUSTER_V = 0.70


def _now() -> str:
    return _dt.datetime.now().astimezone().isoformat(timespec="seconds")


def contrast_label(d: dict) -> str:
    c = d.get("contrast") or {}
    t, r = c.get("treated"), c.get("reference")
    return f"{t} vs {r}" if t or r else d.get("id", "")


# ---------------------------------------------------------------- attempts (disclosure)

def load_attempts(project, dataset: str | None = None, contrast: str | None = None) -> list[dict]:
    f = Path(project) / ATTEMPTS_FILE
    if not f.exists():
        return []
    out = []
    for line in f.read_text(encoding="utf-8").splitlines():
        try:
            row = json.loads(line) if line.strip() else None
        except ValueError:
            row = None
        if not row or (dataset is not None and row.get("dataset") != dataset) \
                or (contrast is not None and row.get("contrast") != contrast):
            continue
        out.append(row)
    return out


def record_attempt(project, run_id: str | None, dataset: str, contrast: str, outcome: str,
                   summary: dict | None = None, trigger: str = "run") -> dict:
    """Append one run of (dataset, contrast) to results/attempts.jsonl."""
    from . import provenance
    brief = {k: summary[k] for k in ("n_cells", "n_spots", "n_samples", "n_genes", "n_features")
             if isinstance(summary, dict) and k in summary}
    if isinstance(summary, dict) and isinstance(summary.get("de"), dict):
        brief["de"] = summary["de"]
    safe_summary = provenance.redact_secrets(brief)
    rec = {"attempt": len(load_attempts(project, dataset=dataset, contrast=contrast)) + 1, "time": _now(),
           "run_id": run_id or "", "dataset": provenance.safe_text(dataset),
           "contrast": provenance.safe_text(contrast), "trigger": provenance.safe_text(trigger),
           "changes": provenance.redact_secrets([]),
           "outcome": provenance.safe_text(outcome),
           **({"summary": safe_summary} if safe_summary else {})}
    f = Path(project) / ATTEMPTS_FILE
    f.parent.mkdir(parents=True, exist_ok=True)
    with f.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(rec, ensure_ascii=False, default=str) + "\n")
    return rec


def _md_cell(val) -> str:
    return re.sub(r"\s+", " ", str(val if val is not None else "")).strip().replace("|", "\\|")


def attempts_report_section(project) -> list[str]:
    """Every run of a (dataset, contrast) that was run 3 or more times, for the report."""
    grouped: dict[tuple, list[dict]] = {}
    for row in load_attempts(project):
        grouped.setdefault((row.get("dataset", ""), row.get("contrast", "")), []).append(row)
    flagged = [(k, rows) for k, rows in grouped.items() if len(rows) >= ATTEMPT_DISCLOSURE_THRESHOLD]
    if not flagged:
        return []
    lines = ["### Reruns and parameter adjustments", "",
             "Comparisons with 3 or more attempts list every run for transparency:", "",
             "| Dataset | Contrast | Attempt | Run | Trigger | Changes | Outcome |", "|---|---|---|---|---|---|---|"]
    for (ds, contrast), rows in flagged:
        for r in rows:
            ch = "; ".join(r.get("changes") or []) or "settings in that run's plan"
            lines.append(f"| {_md_cell(ds)} | {_md_cell(contrast)} | {r.get('attempt')} | "
                         f"`{_md_cell(r.get('run_id') or '-')}` | {_md_cell(r.get('trigger', ''))} | "
                         f"{_md_cell(ch)} | {_md_cell(r.get('outcome', ''))} |")
    return lines + [""]


def effective_dataset(project, d: dict, summary: dict | None = None) -> dict:
    """The dataset block a run actually executed, when an older BioFlow stored one (summary effective_plan)."""
    s = summary if summary is not None else _load_summary(Path(project), d["id"])
    eff = s.get("effective_plan") if isinstance(s, dict) else None
    return eff if isinstance(eff, dict) and eff.get("id") == d.get("id") else d


# ---------------------------------------------------------------- checks

def _load_summary(project: Path, ds: str) -> dict:
    sf = project / "results" / "summary" / f"{ds}.json"
    try:
        return json.loads(sf.read_text(encoding="utf-8")) if sf.exists() else {}
    except (OSError, ValueError):
        return {}


def _issue(ds: str, key: str, level: str, msg: str, fix: str, card: str | None = None) -> dict:
    return {"dataset": ds, "key": key, "level": level, "msg": msg, "fix": fix, "card": card}


def _cramers_v_weighted(batches: list, labels: list, weights: list[float]) -> float:
    df = pd.DataFrame({"b": batches, "c": labels, "w": weights})
    tab = df.pivot_table(index="b", columns="c", values="w", aggfunc="sum", fill_value=0.0).to_numpy(dtype=float)
    if min(tab.shape) < 2 or tab.sum() <= 0:
        return 0.0
    n = tab.sum()
    exp = tab.sum(1, keepdims=True) * tab.sum(0, keepdims=True) / n
    mask = exp > 0
    chi2 = float(((tab[mask] - exp[mask]) ** 2 / exp[mask]).sum())
    return float(np.sqrt(chi2 / (n * (min(tab.shape) - 1))))


def _de_totals(d: dict, summary: dict) -> tuple[bool, int, int]:
    """(de_ran, total_tested, total_sig)."""
    de_step = next((s for s in d.get("steps") or [] if s.get("step") == "de"), None)
    de_ran = bool(de_step and de_step.get("card"))
    de = summary.get("de")
    if not isinstance(de, dict) or not de:
        return de_ran, 0, 0
    if "tested" in de:
        return True, int(de.get("tested", 0)), int(de.get("up", 0)) + int(de.get("down", 0))
    tested = sum(int(v.get("tested", 0)) for v in de.values() if isinstance(v, dict))
    sig = sum(int(v.get("up", 0)) + int(v.get("down", 0)) for v in de.values() if isinstance(v, dict))
    return de_ran or tested > 0, tested, sig


def check_dataset(project, d: dict, summary: dict | None = None) -> list[dict]:
    """Quality checks for one finished dataset block. Gate issues are reviewed in their own section."""
    from . import bench
    project = Path(project)
    ds = d["id"]
    summary = summary if summary is not None else _load_summary(project, ds)
    out: list[dict] = []

    for st in d.get("steps") or []:  # a card whose benchmark fails
        cid = st.get("card")
        if not cid or cid == "adhoc":
            continue
        try:
            bs = bench.summary(cid)
        except KeyError:
            continue
        if bs.get("grade") == "fail":
            alts = []
            for alt in st.get("alternatives") or []:
                try:
                    if alt.get("card") and bench.summary(alt["card"]).get("grade") == "pass":
                        alts.append(alt["card"])
                except KeyError:
                    pass
            out.append(_issue(ds, f"bench_fail:{cid}", "warn",
                              f"方法卡 {cid} 的基准没过：{', '.join(bs.get('failed') or [])}",
                              (f"可换成方案里基准通过的备选：{', '.join(alts)}" if alts else "在报告里注明"), cid))

    de_card = next((s.get("card") for s in d.get("steps") or [] if s.get("step") == "de"), None)
    if (d.get("recipe") in ("bulk_condition", "omics_condition") and de_card in ("bulk_deseq2", "limma_moderated_t")
            and len({s.get("batch") for s in d.get("samples") or [] if s.get("batch")}) > 1
            and not (d.get("features") or {}).get("batch_confounded")
            and "batch" not in list(((d.get("params") or {}).get("de") or {}).get("covariates") or [])):
        out.append(_issue(ds, "batch_not_modelled", "warn", "多批次且批次和分组不混杂，但差异模型里没有 batch",
                          "在 params.de.covariates 加 batch 后重跑", de_card))

    for blk, key in (("annotation", "cell_types"), ("domains", "domains")):
        counts = summary.get(key)
        if isinstance(counts, dict) and counts:
            total = sum(counts.values())
            un = counts.get("Unassigned", 0)
            if total > 0 and un / total > UNASSIGNED_MAX:
                cur = float(((d.get("params") or {}).get(blk) or {}).get("min_score", 0.5))
                fix = (f"把 params.{blk}.min_score 从 {cur} 降到 {max(MIN_SCORE_FLOOR, round(cur * 0.5, 3))} 后重跑，"
                       "或补充 marker" if cur > MIN_SCORE_FLOOR else "min_score 已到下限：补充 marker 或换参考注释")
                out.append(_issue(ds, "high_unassigned", "warn",
                                  f"{un / total:.1%} 的{'细胞' if key == 'cell_types' else 'spot'}是 Unassigned"
                                  f"（> {UNASSIGNED_MAX:.0%}）", fix, "leiden_marker_annotation"))

    qc_f = project / "results" / "tables" / ds / "qc_summary.csv"
    if not qc_f.exists():
        qc_f = project / "results" / "tables" / "qc_summary.csv"
    cur_mt = ((d.get("params") or {}).get("qc") or {}).get("max_pct_mt", "auto")
    if d.get("modality") != "snRNA-seq" and qc_f.exists() and cur_mt != "auto":
        try:
            q = pd.read_csv(qc_f)
        except Exception:  # noqa: BLE001
            q = pd.DataFrame()
        loss = False
        if {"n_removed", "n_cells_before"} <= set(q.columns):
            loss = bool((q["n_removed"].astype(float) / q["n_cells_before"].astype(float).clip(lower=1.0) > 0.30).any())
        if loss:
            out.append(_issue(ds, "qc_fixed_mt_high_loss", "warn",
                              f"固定线粒体上限 max_pct_mt={cur_mt} 让某个样本丢了 30% 以上的细胞",
                              "把 params.qc.max_pct_mt 改回 auto（按数据的 MAD 上限）后重跑", "qc_mad_filtering"))

    if d.get("recipe") == "sc_condition" and not (d.get("features") or {}).get("batch_confounded"):
        st = next((s for s in d.get("steps") or [] if s.get("step") == "integration"), None)
        comp_f = project / "results" / "tables" / ds / "composition.csv"
        batch_of = {str(s.get("sample")): s.get("batch") for s in d.get("samples") or [] if s.get("batch")}
        if st and st.get("card") is None and comp_f.exists() and len(set(batch_of.values())) > 1:
            try:
                c = pd.read_csv(comp_f)
                if {"sample", "cell_type", "n_cells"} <= set(c.columns):
                    c = c.assign(batch=c["sample"].astype(str).map(batch_of)).dropna(subset=["batch"])
                    v = _cramers_v_weighted(c["batch"].tolist(), c["cell_type"].tolist(),
                                            c["n_cells"].astype(float).tolist()) if len(c) else 0.0
                    if v >= BATCH_CLUSTER_V:
                        out.append(_issue(ds, "batch_drives_clusters", "warn",
                                          f"没有整合，细胞群和批次高度重合（Cramér's V = {v:.2f}）",
                                          "整合步骤换成方案备选 harmony_integration 后重跑", "harmony_integration"))
            except Exception:  # noqa: BLE001
                pass

    de_ran, tested, sig = _de_totals(d, summary)
    if de_ran and tested > 0 and sig == 0:
        out.append(_issue(ds, "zero_de_genes", "note", f"检验了 {tested} 个特征，没有显著差异（padj < 0.05, |log2FC| > 1）",
                          "如实报告；不要为了出结果去调阈值"))
    return out


def check_project(project) -> list[dict]:
    """check_dataset for every dataset block that has a run summary."""
    from .plan import contrast_blocks, load
    project = Path(project)
    if not (project / "plan.yaml").exists():
        return []
    plan = load(project) or {}
    out = []
    for d in contrast_blocks(plan) if plan else []:
        summary = _load_summary(project, d["id"])
        if summary and not summary.get("dropped"):
            out += check_dataset(project, effective_dataset(project, d, summary), summary)
    return out
