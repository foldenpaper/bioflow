"""Post-run reflection, bounded retries, attempt disclosure and recurring-lesson proposals."""
from __future__ import annotations

import copy
import datetime as _dt
import importlib.util
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

from . import bench, decisions, gate, learn, methods, notebook as nb
from .decisions import DecisionPending
from .project import ROOT, topic_id

MAX_ERROR_RETRIES = 2
MAX_QUALITY_RETRIES = 1
ATTEMPT_DISCLOSURE_THRESHOLD = 3
UNASSIGNED_MAX = 0.30
MIN_SCORE_FLOOR = 0.05
BATCH_CLUSTER_V = 0.70
ATTEMPTS_FILE = "results/attempts.jsonl"
REFLECTION_FILE = "reflection.json"
CORE_STEPS = {"qc", "normalize"}

HIDDEN_VARIABLES = (
    {
        "id": "information_markers",
        "en": "Information & Marker Drift",
        "zh": "信息与先验 Marker 漂移",
        "question": "Do cell-type/domain markers hold for this species, disease state, and injury stage?",
    },
    {
        "id": "measurement_process",
        "en": "Measurement & Ambient Contamination",
        "zh": "测量过程与环境 RNA 污染",
        "question": "Are observed DE/signatures driven by sequencing depth, imputation, or ambient RNA spillover?",
    },
    {
        "id": "boundary_conditions",
        "en": "Anatomical & Sampling Boundaries",
        "zh": "解剖边界与取材窗口条件",
        "question": "Do spatial zonation, anatomical compartments, or ischemic/harvest boundaries confound group labels?",
    },
    {
        "id": "initial_conditions",
        "en": "Baseline & Covariate Coupling",
        "zh": "初始基线与隐性协变量耦合",
        "question": "Are baseline age, sex, donor comorbidity, or batch secretly coupled with condition?",
    },
    {
        "id": "observer_sampling_bias",
        "en": "Dissociation & Denominator Selection Bias",
        "zh": "解离捕获偏好与分母效应",
        "question": "Could selective parenchymal fragility vs immune recovery create artificial composition shifts?",
    },
    {
        "id": "scale_choice",
        "en": "Analytical Scale Choice",
        "zh": "分析尺度选择（细胞 vs 样本 vs 邻域）",
        "question": "Are conclusions drawn at the valid replicate/spatial niche scale rather than pseudoreplicated cells?",
    },
    {
        "id": "history_path",
        "en": "Lagrangian Trajectory & Prior Waves",
        "zh": "历史路径与被遗漏的先发波次",
        "question": "Does a static endpoint miss earlier irreversible necrosis, proliferation, or treatment waves?",
    },
    {
        "id": "nonlocal_effects",
        "en": "Non-Local & Niche Paracrine Effects",
        "zh": "非局域微环境与外周招募效应",
        "question": "Do changes reflect cell-intrinsic regulation or peripheral recruitment / paracrine spillover?",
    },
)

AUDIT_TRIGGER_CAUSES = frozenset({
    "hypothesis_contradicted",
    "zero_de_genes",
    "gate:too_many_de",
    "gate:domains_follow_condition",
    "gate:imputed_hits",
    "gate:batch_confounded",
    "high_unassigned",
    "batch_drives_clusters",
})


def _now() -> str:
    return _dt.datetime.now().astimezone().isoformat(timespec="seconds")


def contrast_label(d: dict) -> str:
    c = d.get("contrast") or {}
    t, r = c.get("treated"), c.get("reference")
    return f"{t} vs {r}" if t or r else d.get("id", "")


def _attempts_path(project) -> Path:
    return Path(project) / ATTEMPTS_FILE


def load_attempts(project, dataset: str | None = None, contrast: str | None = None) -> list[dict]:
    f = _attempts_path(project)
    if not f.exists():
        return []
    out = []
    for line in f.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        try:
            row = json.loads(line)
        except ValueError:
            continue
        if dataset is not None and row.get("dataset") != dataset:
            continue
        if contrast is not None and row.get("contrast") != contrast:
            continue
        out.append(row)
    return out


def record_attempt(project, run_id: str | None, dataset: str, contrast: str, trigger: str,
                   changes: list[str] | str | None, outcome: str, summary: dict | None = None) -> dict:
    """Append one attempt for (dataset, contrast) to results/attempts.jsonl."""
    existing = load_attempts(project, dataset=dataset, contrast=contrast)
    ch = [changes] if isinstance(changes, str) and changes else list(changes or [])
    brief = {}
    if isinstance(summary, dict):
        for k in ("n_cells", "n_spots", "n_samples", "n_genes", "n_features"):
            if k in summary:
                brief[k] = summary[k]
        if isinstance(summary.get("de"), dict):
            brief["de"] = summary["de"]
    rec = {
        "attempt": len(existing) + 1,
        "time": _now(),
        "run_id": run_id or "",
        "dataset": dataset,
        "contrast": contrast,
        "trigger": trigger,
        "changes": ch,
        "outcome": outcome,
        **({"summary": brief} if brief else {}),
    }
    f = _attempts_path(project)
    f.parent.mkdir(parents=True, exist_ok=True)
    with f.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(rec, ensure_ascii=False, default=str) + "\n")
    return rec


def attempt_counts(project) -> dict[tuple[str, str], list[dict]]:
    grouped: dict[tuple[str, str], list[dict]] = {}
    for row in load_attempts(project):
        grouped.setdefault((row.get("dataset", ""), row.get("contrast", "")), []).append(row)
    return grouped


def _md_cell(val) -> str:
    return re.sub(r"\s+", " ", str(val if val is not None else "")).strip().replace("|", "\\|")


def attempts_report_section(project) -> list[str]:
    """Disclose all attempts in the report when a (dataset, contrast) has >= 3 attempts."""
    flagged = [(k, rows) for k, rows in attempt_counts(project).items()
               if len(rows) >= ATTEMPT_DISCLOSURE_THRESHOLD]
    if not flagged:
        return []
    lines = [
        "### Reruns and parameter adjustments", "",
        "Comparisons with 3 or more attempts list every run for transparency:", "",
        "| Dataset | Contrast | Attempt | Run | Trigger | Changes | Outcome |",
        "|---|---|---|---|---|---|---|",
    ]
    for (ds, contrast), rows in flagged:
        for r in rows:
            ch = "; ".join(r.get("changes") or []) or "initial settings"
            lines.append(
                f"| {_md_cell(ds)} | {_md_cell(contrast)} | {r.get('attempt')} | "
                f"`{_md_cell(r.get('run_id') or '-')}` | "
                f"{_md_cell(r.get('trigger', ''))} | {_md_cell(ch)} | {_md_cell(r.get('outcome', ''))} |"
            )
    lines.append("")
    return lines


def _reflection_path(project, run_id: str) -> Path:
    return Path(project) / "results" / "runs" / Path(run_id).name / REFLECTION_FILE


def load_reflection(project, run_id: str | None = None) -> dict | None:
    runs_dir = Path(project) / "results" / "runs"
    if not runs_dir.exists():
        return None
    if run_id is None:
        files = sorted(runs_dir.glob(f"*/{REFLECTION_FILE}"), reverse=True)
        if not files:
            return None
        f = files[0]
    else:
        f = _reflection_path(project, run_id)
    if not f.exists():
        return None
    try:
        return json.loads(f.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def write_reflection(project, run_id: str, entries: list[dict], reviewer: str = "bioflow.reflect",
                     attempts: list[dict] | None = None,
                     dialectical_audits: dict | None = None) -> Path:
    """Write or merge reflection entries for one run into results/runs/<run_id>/reflection.json."""
    f = _reflection_path(project, run_id)
    f.parent.mkdir(parents=True, exist_ok=True)
    existing = load_reflection(project, run_id) or {}
    merged = list(existing.get("entries") or [])
    by_id = {e.get("id"): idx for idx, e in enumerate(merged) if e.get("id")}
    for e in entries:
        clean = {k: v for k, v in e.items() if k != "repair"}
        eid = clean.get("id")
        if eid and eid in by_id:
            merged[by_id[eid]] = clean
        else:
            if eid:
                by_id[eid] = len(merged)
            merged.append(clean)
    all_attempts = attempts if attempts is not None else [
        a for a in load_attempts(project) if a.get("run_id") == run_id
    ]
    merged_audits = {**(existing.get("dialectical_audits") or {}), **(dialectical_audits or {})}
    payload = {
        "run_id": run_id,
        "project": topic_id(Path(project)),
        "time": _now(),
        "reviewer": reviewer,
        "entries": merged,
        "attempts": all_attempts,
    }
    if merged_audits:
        payload["dialectical_audits"] = merged_audits
    f.write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    return f


def _load_summary(project: Path, ds: str) -> dict:
    sf = project / "results" / "summary" / f"{ds}.json"
    if sf.exists():
        try:
            return json.loads(sf.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return {}
    return {}


def _entry(project: Path, ds: str, contrast: str, run_id: str | None, category: str, cause_key: str,
           issue: str, cause: str, action: str, *, card: str | None = None,
           outcome: str = "noted", retry_used: int = 0, helped: bool | None = None,
           repair: dict | None = None) -> dict:
    date_s = _now()[:10]
    proj_name = topic_id(project)
    return {
        "id": f"{ds}:{cause_key}",
        "dataset": ds,
        "contrast": contrast,
        "category": category,
        "cause_key": cause_key,
        "issue": issue,
        "cause": cause,
        "action": action,
        "retry_used": retry_used,
        "helped": helped,
        "outcome": outcome,
        "card": card,
        "source": {
            "project": proj_name,
            "run_id": run_id or "",
            "dataset": ds,
            "date": date_s,
        },
        **({"repair": repair} if repair is not None else {}),
    }


def _cramers_v_weighted(batches: list, labels: list, weights: list[float]) -> float:
    df = pd.DataFrame({"b": batches, "c": labels, "w": weights})
    tab = df.pivot_table(index="b", columns="c", values="w", aggfunc="sum", fill_value=0.0).to_numpy(dtype=float)
    if min(tab.shape) < 2 or tab.sum() <= 0:
        return 0.0
    n = tab.sum()
    row_s = tab.sum(1, keepdims=True)
    col_s = tab.sum(0, keepdims=True)
    exp = row_s * col_s / n
    mask = exp > 0
    chi2 = float(((tab[mask] - exp[mask]) ** 2 / exp[mask]).sum())
    return float(np.sqrt(chi2 / (n * (min(tab.shape) - 1))))


def _de_totals(d: dict, summary: dict) -> tuple[bool, int, int]:
    """Return (de_ran, total_tested, total_sig)."""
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


def review_dataset(project, d: dict, summary: dict | None = None, run_id: str | None = None,
                   reviewer: str = "bioflow.reflect") -> list[dict]:
    """Independent read-only evaluator checking bench scores, gate results, and quality heuristics."""
    project = Path(project)
    ds = d["id"]
    contrast = contrast_label(d)
    summary = summary if summary is not None else _load_summary(project, ds)
    out: list[dict] = []

    # 1. Method-card benchmark checks
    for st in d.get("steps") or []:
        cid = st.get("card")
        if not cid or cid == "adhoc":
            continue
        try:
            bs = bench.summary(cid)
        except KeyError:
            continue
        if bs.get("grade") == "fail":
            passing_alts = []
            for alt in st.get("alternatives") or []:
                ac = alt.get("card")
                if not ac:
                    continue
                try:
                    if bench.summary(ac).get("grade") == "pass":
                        passing_alts.append(ac)
                except KeyError:
                    pass
            alt_note = f" Passing alternatives in plan: {', '.join(passing_alts)}." if passing_alts else ""
            out.append(_entry(
                project, ds, contrast, run_id, "bench", f"bench_fail:{cid}",
                f"Card {cid} failed benchmark cases: {', '.join(bs.get('failed') or [])}",
                f"bench.summary({cid}) grade is fail",
                "Flagged for review; consider switching to a passing alternative." + alt_note,
                card=cid, outcome="flagged",
            ))

    # 2. Gate checks (replicates, batch, multiple testing, pseudoreplication)
    issues = gate.check(project, d, summary) if summary or (project / "results" / "tables" / ds).exists() else []
    de_card = next((s.get("card") for s in d.get("steps") or [] if s.get("step") == "de"), None)
    for i in issues:
        iid = i["id"]
        if (iid == "batch_not_modelled" and d.get("recipe") in ("bulk_condition", "omics_condition")
                and de_card in ("bulk_deseq2", "limma_moderated_t", None)):
            covs = list(((d.get("params") or {}).get("de") or {}).get("covariates") or [])
            if "batch" not in covs:
                out.append(_entry(
                    project, ds, contrast, run_id, "quality", "batch_not_modelled",
                    i["en"], "Multi-batch balanced design without batch covariate in DE model",
                    "Add 'batch' to params.de.covariates and rerun",
                    card=de_card,
                    outcome="repair_suggested",
                    repair={"kind": "add_covariate", "covariate": "batch"},
                ))
                continue
        if i["level"] == "block":
            out.append(_entry(
                project, ds, contrast, run_id, "quality", f"gate:{iid}",
                i["en"], "Statistical gate block",
                "Escalate to user decision (ask); never relax gate rules",
                outcome="escalated_ask",
            ))
        elif i["level"] == "warn":
            out.append(_entry(
                project, ds, contrast, run_id, "quality", f"gate:{iid}",
                i["en"], "Statistical gate warning",
                "Recorded as warning in gate and report limitations",
                outcome="noted",
            ))

    # 3. Quality heuristics
    for blk, key in (("annotation", "cell_types"), ("domains", "domains")):
        counts = summary.get(key)
        if isinstance(counts, dict) and counts:
            total = sum(counts.values())
            unassigned = counts.get("Unassigned", 0)
            if total > 0 and unassigned / total > UNASSIGNED_MAX:
                cur = float(((d.get("params") or {}).get(blk) or {}).get("min_score", 0.5))
                repair = None
                action = f"Unassigned share is {unassigned / total:.1%}, already at min_score floor ({cur})."
                if cur > MIN_SCORE_FLOOR:
                    nxt = max(MIN_SCORE_FLOOR, round(cur * 0.5, 3))
                    repair = {"kind": "tune_param", "block": blk, "param": "min_score", "from": cur, "to": nxt}
                    action = f"Lower params.{blk}.min_score from {cur} to {nxt} and rerun"
                out.append(_entry(
                    project, ds, contrast, run_id, "quality", "high_unassigned",
                    f"{unassigned / total:.1%} of {key.replace('_', ' ')} are Unassigned (> {UNASSIGNED_MAX:.0%})",
                    f"Marker score threshold min_score={cur} left >30% cells/spots Unassigned",
                    action, card="leiden_marker_annotation",
                    outcome="repair_suggested" if repair else "noted", repair=repair,
                ))

    qc_f = project / "results" / "tables" / ds / "qc_summary.csv"
    if not qc_f.exists():
        qc_f = project / "results" / "tables" / "qc_summary.csv"
    if d.get("modality") != "snRNA-seq" and qc_f.exists():
        try:
            qdf = pd.read_csv(qc_f)
        except Exception:
            qdf = pd.DataFrame()
        high_loss = False
        if {"n_removed", "n_cells_before"} <= set(qdf.columns):
            ratio = qdf["n_removed"].astype(float) / qdf["n_cells_before"].astype(float).clip(lower=1.0)
            high_loss = bool((ratio > 0.30).any())
        if not high_loss and "flag" in qdf.columns:
            flags = [str(x) for x in qdf["flag"].fillna("") if str(x).strip()]
            high_loss = any((">30%" in fl.replace(" ", "") or "removed" in fl.lower()) for fl in flags)
        cur_mt = ((d.get("params") or {}).get("qc") or {}).get("max_pct_mt", "auto")
        if high_loss and cur_mt != "auto":
            out.append(_entry(
                project, ds, contrast, run_id, "quality", "qc_fixed_mt_high_loss",
                f"QC flagged >30% cell loss with fixed max_pct_mt={cur_mt}",
                "Fixed mitochondrial cutoff removed >30% of a sample; adaptive MAD cap avoids tissue bias",
                f"Switch params.qc.max_pct_mt from {cur_mt} to 'auto' and rerun",
                card="qc_mad_filtering", outcome="repair_suggested",
                repair={"kind": "tune_param", "block": "qc", "param": "max_pct_mt", "from": cur_mt, "to": "auto"},
            ))

    if d.get("recipe") == "sc_condition" and not (d.get("features") or {}).get("batch_confounded"):
        int_step = next((s for s in d.get("steps") or [] if s.get("step") == "integration"), None)
        comp_f = project / "results" / "tables" / ds / "composition.csv"
        if (int_step and int_step.get("card") is None
                and any(a.get("card") == "harmony_integration" for a in int_step.get("alternatives") or [])
                and comp_f.exists()):
            batch_by_sample = {str(s.get("sample")): s.get("batch") for s in d.get("samples") or [] if s.get("batch")}
            if len(set(batch_by_sample.values())) > 1:
                try:
                    cdf = pd.read_csv(comp_f)
                    if {"sample", "cell_type", "n_cells"} <= set(cdf.columns):
                        cdf = cdf.assign(batch=cdf["sample"].astype(str).map(batch_by_sample)).dropna(subset=["batch"])
                        if len(cdf):
                            v = _cramers_v_weighted(cdf["batch"].tolist(), cdf["cell_type"].tolist(),
                                                    cdf["n_cells"].astype(float).tolist())
                            if v >= BATCH_CLUSTER_V:
                                out.append(_entry(
                                    project, ds, contrast, run_id, "quality", "batch_drives_clusters",
                                    f"Clusters align strongly with batch (Cramer's V = {v:.2f}) without integration",
                                    "Unintegrated multi-batch scRNA-seq clusters separate by batch",
                                    "Switch integration step to harmony_integration from plan alternatives and rerun",
                                    card="harmony_integration", outcome="repair_suggested",
                                    repair={"kind": "switch_card", "step": "integration", "from": None,
                                            "to": "harmony_integration"},
                                ))
                except Exception:
                    pass

    # 4. Scientific findings (NEVER auto-retried)
    for dec in decisions.load(project):
        key = str(dec.get("key") or "")
        if key.startswith(f"{ds}:hypothesis:") and dec.get("level") == "ask":
            out.append(_entry(
                project, ds, contrast, run_id, "scientific", "hypothesis_contradicted",
                dec.get("detail") or dec.get("title") or "Result contradicts stated hypothesis",
                "Observed direction ran opposite to plan.yaml hypothesis",
                "No automatic retry; escalated as ask decision for user judgement",
                outcome="escalated_ask",
            ))

    de_ran, tested, sig = _de_totals(d, summary)
    has_tech_repair = any(e.get("repair") is not None for e in out)
    if de_ran and tested > 0 and sig == 0 and not has_tech_repair:
        out.append(_entry(
            project, ds, contrast, run_id, "scientific", "zero_de_genes",
            f"0 significant DE features out of {tested} tested (padj < 0.05, |log2FC| > 1)",
            "No significant differential expression detected without technical gate failure",
            "No automatic retry (never tune thresholds to chase significance)",
            outcome="noted",
        ))

    return out


def effective_dataset(project, d: dict, summary: dict | None = None) -> dict:
    """Return the executed/repaired dataset block stored for `d` if present, else `d`."""
    s = summary if summary is not None else _load_summary(Path(project), d["id"])
    eff = s.get("effective_plan") if isinstance(s, dict) else None
    return eff if isinstance(eff, dict) and eff.get("id") == d.get("id") else d


def _persist_effective_block(project: Path, plan: dict, cur_d: dict, run_id: str) -> None:
    """Record the actual executed/repaired dataset block in summary/<ds>.json and runs/<run_id>/plan.yaml."""
    import hashlib
    import yaml

    ds = cur_d["id"]
    snap = copy.deepcopy(cur_d)
    sf = project / "results" / "summary" / f"{ds}.json"
    if sf.exists():
        try:
            sdata = json.loads(sf.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            sdata = None
        if isinstance(sdata, dict):
            sdata["effective_plan"] = snap
            sf.write_text(json.dumps(sdata, indent=2, default=str, ensure_ascii=False), encoding="utf-8")
    if run_id:
        rdir = project / "results" / "runs" / Path(run_id).name
        pf = rdir / "plan.yaml"
        if pf.exists():
            try:
                rplan = yaml.safe_load(pf.read_text(encoding="utf-8")) or {}
            except Exception:
                rplan = None
            if isinstance(rplan, dict):
                rplan["datasets"] = [snap if x.get("id") == ds else x for x in rplan.get("datasets") or []]
                txt = yaml.safe_dump(rplan, allow_unicode=True, sort_keys=False)
                pf.write_text(txt, encoding="utf-8")
                rj = rdir / "run.json"
                if rj.exists():
                    try:
                        rec = json.loads(rj.read_text(encoding="utf-8"))
                        rec["plan_sha256"] = hashlib.sha256(txt.encode("utf-8")).hexdigest()
                        rj.write_text(json.dumps(rec, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
                    except (OSError, ValueError):
                        pass


def dialectical_audit(project, d: dict, summary: dict | None, entries: list[dict]) -> dict | None:
    """Run Pro/Con adversarial critique + 8-hidden-variable diagnostics when scientific conflicts or flags occur."""
    ds = str(d.get("id") or "")
    ds_entries = [e for e in entries if e.get("dataset") in (ds, "", None)]
    triggers = [
        e for e in ds_entries
        if e.get("category") == "scientific" or str(e.get("cause_key") or "") in AUDIT_TRIGGER_CAUSES
    ]
    if not triggers:
        return None

    project = Path(project)
    summary = summary if isinstance(summary, dict) else _load_summary(project, ds)
    causes = {str(e.get("cause_key") or "") for e in ds_entries}
    steps = d.get("steps") or []
    step_cards = {str(s.get("step") or ""): s.get("card") for s in steps}
    all_cards = {str(s.get("card") or "") for s in steps}
    recipe = str(d.get("recipe") or "")
    contrast = contrast_label(d)

    unassigned_share = 0.0
    cts = summary.get("cell_types") or {}
    if isinstance(cts, dict) and sum(cts.values()) > 0:
        unassigned_share = float(cts.get("Unassigned", 0)) / float(sum(cts.values()))

    max_comp_shift = 0.0
    fr = summary.get("mean_fraction") or {}
    ref = (d.get("contrast") or {}).get("reference")
    trt = (d.get("contrast") or {}).get("treated")
    if isinstance(fr, dict) and ref in fr and trt in fr:
        for ct in set(fr[ref]) | set(fr[trt]):
            max_comp_shift = max(max_comp_shift, abs(float(fr[trt].get(ct, 0.0)) - float(fr[ref].get(ct, 0.0))))

    high_qc_loss = False
    qc_f = project / "results" / "tables" / ds / "qc_summary.csv"
    if qc_f.is_file():
        try:
            qdf = pd.read_csv(qc_f)
            if {"n_removed", "n_cells_before"} <= set(qdf.columns):
                loss = qdf["n_removed"].astype(float) / qdf["n_cells_before"].astype(float).clip(lower=1.0)
                high_qc_loss = bool((loss > 0.30).any())
        except Exception:
            pass

    comp_test_sig = False
    ct_f = project / "results" / "tables" / ds / "composition_test.csv"
    if ct_f.is_file():
        try:
            ctdf = pd.read_csv(ct_f)
            padj_col = next((c for c in ("padj", "fdr", "FDR") if c in ctdf.columns), None)
            if padj_col:
                comp_test_sig = bool((pd.to_numeric(ctdf[padj_col], errors="coerce") < 0.05).any())
        except Exception:
            pass

    pro_args: list[str] = []
    if (d.get("features") or {}).get("min_reps", 0) >= 2:
        pro_args.append(f"Biological-replicate inference enforced for {contrast} (min_reps >= 2).")
    _de_ran, tested, sig = _de_totals(d, summary)
    if sig > 0:
        pro_args.append(f"Detected {sig} significant DE feature(s) across {tested} tested genes.")
    if comp_test_sig:
        pro_args.append("Sample-level composition_test.csv shows statistically tested population shifts.")
    if not pro_args:
        pro_args.append("Standardized preprocessing and provenance checks ran under approved plan.")

    con_args = [f"{e.get('cause_key')}: {e.get('issue')}" for e in triggers]
    if "hypothesis_contradicted" in causes:
        con_args.append("Observed direction contradicts pre-registered hypothesis; beware post-hoc narrative overfitting.")
    if recipe == "sc_condition" and "ambient_decontx" not in all_cards and "ambient_decont" not in all_cards:
        con_args.append("Single-cell workflow ran without explicit ambient RNA decontamination (ambient_decontx).")

    statuses: dict[str, tuple[str, str]] = {}
    statuses["information_markers"] = (
        ("flagged", f"high_unassigned or Unassigned={unassigned_share:.1%} (>15%)")
        if ("high_unassigned" in causes or unassigned_share > 0.15)
        else ("low_risk", f"Unassigned share {unassigned_share:.1%}")
    )
    has_decont = ("ambient_decontx" in all_cards) or ("ambient_decont" in all_cards)
    if ({"gate:too_many_de", "gate:imputed_hits", "qc_fixed_mt_high_loss"} & causes) or (
        recipe == "sc_condition" and "hypothesis_contradicted" in causes and not has_decont
    ):
        statuses["measurement_process"] = (
            "flagged",
            "Technical DE saturation, imputed share, fixed-MT loss, or missing ambient_decontx on conflicted scRNA-seq.",
        )
    else:
        statuses["measurement_process"] = ("low_risk", "No severe technical saturation or ambient flag detected.")

    if ("gate:domains_follow_condition" in causes) or (
        recipe == "spatial_condition" and not (d.get("params") or {}).get("gradient")
    ):
        statuses["boundary_conditions"] = (
            "flagged",
            "Clusters follow condition or spatial dataset lacks an anatomical gradient specification.",
        )
    else:
        statuses["boundary_conditions"] = ("low_risk", "No anatomical boundary drift flag triggered.")

    covs = ((d.get("params") or {}).get("de") or {}).get("covariates") or []
    multi_batch = (d.get("features") or {}).get("n_batches", 1) > 1
    if ({"gate:batch_confounded", "batch_not_modelled"} & causes) or (multi_batch and "batch" not in covs and not step_cards.get("integration")):
        statuses["initial_conditions"] = (
            "flagged",
            "Batch/condition confounding or unmodelled multi-batch baseline detected.",
        )
    else:
        statuses["initial_conditions"] = ("low_risk", "Batches/covariates accounted for.")

    if recipe == "sc_condition" and (max_comp_shift > 0.15 or comp_test_sig or high_qc_loss):
        statuses["observer_sampling_bias"] = (
            "flagged",
            f"Large cell-fraction shift ({max_comp_shift:.1%}) or >30% QC cell loss risks dissociation denominator bias.",
        )
    else:
        statuses["observer_sampling_bias"] = ("low_risk", "No severe cell-loss or fraction swing detected.")

    if {"gate:domains_follow_condition", "gate:cell_level_de", "gate:unit_mismatch"} & causes:
        statuses["scale_choice"] = (
            "flagged",
            "Scale mismatch (domains follow condition or unit/pseudoreplication warning).",
        )
    else:
        statuses["scale_choice"] = ("low_risk", "Inference anchored at biological-replicate pseudobulk/sample scale.")

    has_time_cov = any("time" in str(c).lower() or "stage" in str(c).lower() for c in covs)
    if "hypothesis_contradicted" in causes and not has_time_cov:
        statuses["history_path"] = (
            "flagged",
            "Contradicted hypothesis without time-course/stage covariate; check prior necrosis/repair wave.",
        )
    elif not has_time_cov:
        statuses["history_path"] = ("check", "Single static comparison without longitudinal covariate; verify timing window.")
    else:
        statuses["history_path"] = ("low_risk", "Temporal/stage factor included in covariates.")

    if "hypothesis_contradicted" in causes or recipe == "sc_condition":
        statuses["nonlocal_effects"] = (
            "check",
            "Distinguish cell-intrinsic transcriptional shift from immune recruitment or niche paracrine signaling.",
        )
    else:
        statuses["nonlocal_effects"] = ("low_risk", "No acute cell-extrinsic conflict flagged.")

    hv_rows = []
    for hv in HIDDEN_VARIABLES:
        st, ev = statuses[hv["id"]]
        hv_rows.append({**hv, "status": st, "evidence": ev})

    return {
        "dataset": ds,
        "contrast": contrast,
        "triggers": [e.get("cause_key") for e in triggers],
        "pro_arguments": pro_args,
        "con_arguments": con_args,
        "hidden_variables": hv_rows,
        "flagged_hidden_variables": [h["id"] for h in hv_rows if h["status"] == "flagged"],
    }


def format_dialectical_md(audit: dict) -> str:
    lines = [
        f"## Dialectical Audit: {audit.get('dataset', '')} ({audit.get('contrast', '')})",
        "",
        "Triggers: " + ", ".join(str(t) for t in (audit.get("triggers") or [])),
        "",
        "### Pro (supports current signal)",
        *[f"- {p}" for p in (audit.get("pro_arguments") or [])],
        "",
        "### Con (adversarial counterarguments)",
        *[f"- {c}" for c in (audit.get("con_arguments") or [])],
        "",
        "### 8 Hidden-Variable Diagnostics",
        "| Variable | Status | Question & Evidence |",
        "|---|---|---|",
    ]
    for h in audit.get("hidden_variables") or []:
        lines.append(f"| {h['en']} ({h['zh']}) | `{h['status']}` | {h['evidence']} ({h['question']}) |")
    return "\n".join(lines)


def review_project(project, dataset: str | None = None, run_id: str | None = None,
                   reviewer: str = "bioflow.reflect", write: bool = True) -> dict:
    """Run independent reflection over a finished project (from disk) and optionally write reflection.json."""
    from . import plan as pl, provenance as pv

    project = Path(project)
    plan = pl.load(project)
    if run_id is None:
        runs = pv.list_runs(project, limit=1)
        run_id = runs[0]["id"] if runs else "manual"
    entries: list[dict] = []
    audits: dict[str, dict] = {}
    for d in pl.contrast_blocks(plan):
        if dataset and d.get("id") != dataset:
            continue
        eff_d = effective_dataset(project, d)
        ds_entries = review_dataset(project, eff_d, summary=None, run_id=run_id, reviewer=reviewer)
        entries.extend(ds_entries)
        audit = dialectical_audit(project, eff_d, summary=None, entries=ds_entries)
        if audit is not None:
            audits[eff_d["id"]] = audit
    path = None
    if write:
        path = write_reflection(project, run_id, entries, reviewer=reviewer, dialectical_audits=audits or None)
    return {
        "run_id": run_id,
        "project": topic_id(project),
        "reviewer": reviewer,
        "entries": [{k: v for k, v in e.items() if k != "repair"} for e in entries],
        **({"dialectical_audits": audits} if audits else {}),
        "path": str(path) if path else None,
    }


def _card_available(card_id: str | None) -> tuple[bool, str]:
    if card_id is None:
        return True, ""
    try:
        card = methods.get(card_id)
    except KeyError:
        return False, f"unknown card {card_id}"
    if card.get("language") == "r":
        return False, "R runner not implemented"
    if card.get("status") == "draft":
        return False, "draft card has no code"
    for pkg in (card.get("requires") or {}).get("packages") or []:
        mod = re.split(r"[<>=!~;\[\s]+", str(pkg).strip())[0]
        if not mod:
            continue
        mod = {"scikit-learn": "sklearn", "scikit-misc": "skmisc", "pyyaml": "yaml"}.get(mod.lower(), mod)
        try:
            if importlib.util.find_spec(mod) is None:
                return False, f"missing package {mod}"
        except ModuleNotFoundError:
            return False, f"missing package {mod}"
    try:
        if bench.summary(card_id).get("grade") == "fail":
            return False, "benchmark failed"
    except KeyError:
        pass
    return True, ""


def _failed_snapshot(project: Path, ds: str) -> set[tuple[str, str, str]]:
    rows = nb.read_progress(project).get("datasets", {}).get(ds, [])
    return {
        (str(r.get("step") or ""), str(r.get("updated") or ""), str(r.get("method") or "").strip())
        for r in rows if r.get("status") == "failed"
    }


def _detect_failed_step(project: Path, ds: str, d: dict, exc: BaseException,
                        prev_failed: set[tuple[str, str, str]] | None = None) -> str | None:
    msg = str(exc)
    if "adhoc:" in msg.lower():
        return None
    rows = nb.read_progress(project).get("datasets", {}).get(ds, [])
    running_rows = [r for r in rows if r.get("status") == "running"]
    active_non_card = any(str(r.get("method") or "").startswith("bioflow.") for r in running_rows)
    if active_non_card:
        return None
    new_failed = [
        r for r in rows
        if r.get("status") == "failed" and (
            prev_failed is None
            or (str(r.get("step") or ""), str(r.get("updated") or ""), str(r.get("method") or "").strip()) not in prev_failed
        )
    ]
    steps = d.get("steps") or []
    for r in reversed(new_failed):
        fc = str(r.get("method") or "").strip()
        if fc.startswith("adhoc:"):
            return None
        for st in steps:
            if st.get("card") and st["card"] == fc:
                return None if st["card"] == "adhoc" else st["step"]
    for st in steps:
        cid = st.get("card")
        if cid and cid in msg:
            return None if cid == "adhoc" else st["step"]
    for st in steps:
        sname = st.get("step")
        if sname and re.search(rf"\b{re.escape(str(sname))}\b", msg.lower()):
            return None if st.get("card") == "adhoc" else sname
    return None


def plan_error_repair(d: dict, exc: BaseException, failed_step: str | None = None,
                      tried: set[tuple[str, str | None]] | None = None) -> dict | None:
    """Pick the next valid alternative ONLY from plan.yaml's step alternatives."""
    if failed_step is None:
        return None
    tried = tried or set()
    steps = d.get("steps") or []
    candidates = [st for st in steps if st.get("step") == failed_step]
    if not candidates:
        return None
    for st in candidates:
        sname = st.get("step")
        if st.get("card") == "adhoc":
            return None
        for alt in st.get("alternatives") or []:
            ac = alt.get("card")
            if ac is None and (st.get("card") is not None or sname in CORE_STEPS):
                continue
            if (sname, ac) in tried:
                continue
            ok, _ = _card_available(ac)
            if ok:
                return {
                    "kind": "switch_card",
                    "step": sname,
                    "from": st.get("card"),
                    "to": ac,
                    "why": alt.get("when") or "",
                }
    return None


def apply_repair(d: dict, repair: dict) -> dict:
    """Return a deep copy of dataset block `d` with one legal repair applied."""
    out = copy.deepcopy(d)
    kind = repair.get("kind")
    if kind == "switch_card":
        sname, new_card = repair["step"], repair["to"]
        for st in out.get("steps") or []:
            if st.get("step") == sname:
                old = st.get("card")
                alts = [a for a in st.get("alternatives") or [] if a.get("card") != new_card]
                alts.append({"card": old, "when": "previous default (retried)"})
                st["card"] = new_card
                st["alternatives"] = alts
                st["why"] = f"auto-retried from {old or 'skip'} to {new_card or 'skip'}"
                break
    elif kind == "tune_param":
        blk, param, to_val = repair["block"], repair["param"], repair["to"]
        out.setdefault("params", {}).setdefault(blk, {})[param] = to_val
    elif kind == "add_covariate":
        cov = repair["covariate"]
        covs = out.setdefault("params", {}).setdefault("de", {}).setdefault("covariates", [])
        if cov not in covs:
            covs.append(cov)
    else:
        raise ValueError(f"unknown repair kind {kind!r}")
    return out


def _repair_note(repair: dict) -> str:
    k = repair.get("kind")
    if k == "switch_card":
        return f"step {repair['step']}: {repair.get('from') or 'skip'} -> {repair.get('to') or 'skip'}"
    if k == "tune_param":
        return f"params.{repair['block']}.{repair['param']}: {repair.get('from')} -> {repair.get('to')}"
    if k == "add_covariate":
        return f"params.de.covariates += {repair['covariate']}"
    return str(repair)


def run_block_with_reflection(project, plan: dict, d: dict, ctx: dict, runner, run_id: str) -> dict | None:
    """Execute one dataset block with bounded error (<=2) and quality (<=1) retries."""
    from . import recipes

    project = Path(project)
    ds = d["id"]
    contrast = contrast_label(d)
    cur_d = copy.deepcopy(d)
    error_retries = 0
    quality_retries = 0
    tried_repairs: set[tuple[str, str | None]] = {
        (st.get("step"), st.get("card")) for st in cur_d.get("steps") or [] if st.get("step")
    }
    entries: list[dict] = []
    pending_changes: list[str] = []

    def _flush(block: dict, summ: dict | None) -> None:
        audit = dialectical_audit(project, block, summary=summ, entries=entries)
        write_reflection(project, run_id, entries, dialectical_audits={ds: audit} if audit else None)

    while True:
        prev_failed = _failed_snapshot(project, ds)
        try:
            res = runner(project, plan, cur_d, ctx)
            break
        except DecisionPending as e:
            record_attempt(project, run_id, ds, contrast, "error_retry" if pending_changes else "initial",
                           pending_changes, "paused")
            recipes._paused(project, ds, e.decision)
            _flush(cur_d, None)
            return None
        except Exception as exc:
            err_txt = f"{type(exc).__name__}: {exc}"[:240]
            record_attempt(project, run_id, ds, contrast, "error_retry" if pending_changes else "initial",
                           pending_changes, f"failed: {err_txt}")
            failed_step = _detect_failed_step(project, ds, cur_d, exc, prev_failed=prev_failed)
            repair = (plan_error_repair(cur_d, exc, failed_step=failed_step, tried=tried_repairs)
                      if error_retries < MAX_ERROR_RETRIES else None)
            cause_key = f"error:{type(exc).__name__}:{failed_step or 'run'}"
            if repair is not None:
                error_retries += 1
                tried_repairs.add((repair["step"], repair.get("from")))
                tried_repairs.add((repair["step"], repair["to"]))
                note = _repair_note(repair)
                pending_changes = [note]
                e = _entry(
                    project, ds, contrast, run_id, "error", cause_key,
                    err_txt, f"Step {repair['step']} failed with {type(exc).__name__}",
                    f"Auto-retry {error_retries}/{MAX_ERROR_RETRIES}: {note}",
                    card=repair.get("from"), outcome="retrying", retry_used=error_retries,
                )
                e["id"] = f"{ds}:{cause_key}:retry{error_retries}"
                entries.append(e)
                decisions.notify(
                    project, f"{ds}:reflect:error_retry_{error_retries}",
                    f"Auto-retried {repair['step']} after error",
                    f"{err_txt}. Switched via plan alternative: {note}.",
                    dataset=ds, step=repair["step"],
                )
                cur_d = apply_repair(cur_d, repair)
                continue

            for e in entries:
                if e.get("category") == "error" and e.get("helped") is None:
                    e["helped"] = False
                    e["outcome"] = "failed"
            entries.append(_entry(
                project, ds, contrast, run_id, "error", cause_key,
                err_txt, f"Failed after {error_retries} auto-retry(s); no remaining valid alternative",
                "Escalated to user decision (ask)",
                card=None, outcome="escalated_ask", retry_used=error_retries, helped=False,
            ))
            _flush(cur_d, None)
            q = decisions.record(
                project, f"{ds}:reflect:error", "ask",
                f"Run failed after {error_retries} auto-retry(s)",
                err_txt, dataset=ds, step="09",
                options=[
                    {"id": "fix", "label": "Fix the plan or data and rerun",
                     "consequence": "The dataset waits until the issue is fixed."},
                    {"id": "drop", "label": "Drop this dataset",
                     "consequence": "It stays in the ledger as excluded."},
                ],
                recommended="fix",
            )
            recipes._paused(project, ds, q)
            return None

    for e in entries:
        if e.get("category") == "error" and e.get("helped") is None:
            e["helped"] = True
            e["outcome"] = "recovered"

    if res is None or res.get("dropped"):
        outcome = "dropped" if (res and res.get("dropped")) else "paused"
        record_attempt(project, run_id, ds, contrast, "error_retry" if pending_changes else "initial",
                       pending_changes, outcome)
        found = review_dataset(project, cur_d, summary={}, run_id=run_id)
        entries.extend(found)
        _flush(cur_d, {})
        return res

    record_attempt(project, run_id, ds, contrast, "error_retry" if error_retries else "initial",
                   pending_changes, "ok", summary=res)
    found = review_dataset(project, cur_d, summary=res, run_id=run_id)
    has_sci_or_ask = (
        any(e.get("category") == "scientific" or e.get("outcome") == "escalated_ask" for e in found)
        or any(q.get("dataset") == ds for q in decisions.pending(project))
    )
    q_repair_entry = (
        None if has_sci_or_ask
        else next((e for e in found if e.get("category") == "quality" and e.get("repair")), None)
    )

    if q_repair_entry and quality_retries < MAX_QUALITY_RETRIES:
        quality_retries += 1
        repair = q_repair_entry["repair"]
        note = _repair_note(repair)
        decisions.notify(
            project, f"{ds}:reflect:quality_retry_{quality_retries}",
            f"Quality check triggered auto-retry: {q_repair_entry['cause_key']}",
            f"{q_repair_entry['issue']}. Retried with {note}.",
            dataset=ds, step=repair.get("step") or "09",
        )
        cur_d2 = apply_repair(cur_d, repair)
        try:
            res2 = runner(project, plan, cur_d2, ctx)
        except DecisionPending as e:
            record_attempt(project, run_id, ds, contrast, "quality_retry", [note], "paused")
            q_repair_entry["retry_used"] = 1
            q_repair_entry["helped"] = False
            q_repair_entry["outcome"] = "paused"
            entries.extend(found)
            _flush(cur_d2, None)
            recipes._paused(project, ds, e.decision)
            return None
        except Exception as exc:
            err_txt = f"{type(exc).__name__}: {exc}"[:240]
            record_attempt(project, run_id, ds, contrast, "quality_retry", [note], f"failed: {err_txt}")
            (project / "results" / "summary" / f"{ds}.json").unlink(missing_ok=True)
            q_repair_entry["retry_used"] = 1
            q_repair_entry["helped"] = False
            q_repair_entry["outcome"] = "escalated_ask"
            entries.extend(found)
            _flush(cur_d2, None)
            q = decisions.record(
                project, f"{ds}:reflect:quality_retry_error", "ask",
                "Quality auto-retry failed",
                err_txt, dataset=ds, step=repair.get("step") or "09",
                options=[
                    {"id": "fix", "label": "Fix the plan or data and rerun",
                     "consequence": "The dataset waits until the issue is fixed."},
                    {"id": "drop", "label": "Drop this dataset",
                     "consequence": "It stays in the ledger as excluded."},
                ],
                recommended="fix",
            )
            recipes._paused(project, ds, q)
            return None

        if res2 is None or res2.get("dropped"):
            outcome2 = "dropped" if (res2 and res2.get("dropped")) else "paused"
            record_attempt(project, run_id, ds, contrast, "quality_retry", [note], outcome2)
            q_repair_entry["retry_used"] = 1
            q_repair_entry["helped"] = False
            q_repair_entry["outcome"] = outcome2
            entries.extend(found)
            _flush(cur_d2, res2)
            return res2

        _persist_effective_block(project, plan, cur_d2, run_id)
        record_attempt(project, run_id, ds, contrast, "quality_retry", [note], "ok", summary=res2)
        found2 = review_dataset(project, cur_d2, summary=res2, run_id=run_id)
        still_present = any(x.get("cause_key") == q_repair_entry["cause_key"] for x in found2)
        q_repair_entry["retry_used"] = 1
        q_repair_entry["helped"] = not still_present
        q_repair_entry["outcome"] = "improved" if not still_present else "unchanged"
        q_repair_entry["action"] = f"Applied {note}; issue {'resolved' if not still_present else 'persisted'}"
        entries.append(q_repair_entry)
        seen_keys = {q_repair_entry["cause_key"]}
        for x in found2:
            if x["cause_key"] not in seen_keys:
                seen_keys.add(x["cause_key"])
                entries.append(x)
        _flush(cur_d2, res2)
        return res2

    _persist_effective_block(project, plan, cur_d, run_id)
    entries.extend(found)
    _flush(cur_d, res)
    return res


def collect_reflections(base) -> list[dict]:
    """Read all reflection.json files across all topics under `base`."""
    out = []
    for proj in nb.all_topics(base):
        runs_dir = proj / "results" / "runs"
        if not runs_dir.exists():
            continue
        for f in sorted(runs_dir.glob(f"*/{REFLECTION_FILE}")):
            try:
                data = json.loads(f.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                continue
            for e in data.get("entries") or []:
                src = e.get("source") or {}
                out.append({
                    **e,
                    "source": {
                        "project": src.get("project") or topic_id(proj),
                        "run_id": src.get("run_id") or data.get("run_id") or f.parent.name,
                        "dataset": src.get("dataset") or e.get("dataset") or "",
                        "date": src.get("date") or str(data.get("time") or "")[:10],
                    },
                })
    return out


def _existing_lesson_markers(root: Path) -> set[str]:
    markers = set()
    f = root / "LESSONS.md"
    if f.exists():
        for line in f.read_text(encoding="utf-8").splitlines():
            if line.startswith("- ["):
                markers.add(line.lower())
    for item in learn._read_lessons(root):
        markers.add(str(item.get("id") or "").lower())
        markers.add(str(item.get("text") or "").lower())
    log_f = learn.paths(root)["log"]
    if log_f.exists():
        for line in log_f.read_text(encoding="utf-8").splitlines():
            try:
                rec = json.loads(line)
            except ValueError:
                continue
            if rec.get("kind") == "lesson" and rec.get("action") == "reject":
                markers.add(str(rec.get("id") or "").lower())
    return markers


def promote_recurring(base, min_projects: int = 2, root: Path = ROOT) -> list[dict]:
    """Propose a lesson in learn/inbox/lessons.yaml when the same cause_key recurs across >= min_projects."""
    groups: dict[str, list[dict]] = {}
    for e in collect_reflections(base):
        ck = str(e.get("cause_key") or "").strip()
        if not ck:
            continue
        groups.setdefault(ck, []).append(e)

    markers = _existing_lesson_markers(root)
    proposed = []
    for ck, items in sorted(groups.items()):
        projects = sorted({(x["source"]["project"], x["source"]["run_id"], x["source"]["date"]) for x in items})
        distinct_projs = {p[0] for p in projects}
        if len(distinct_projs) < min_projects:
            continue
        lid = "reflect_" + re.sub(r"[^a-z0-9]+", "_", ck.lower()).strip("_")[:32]
        if lid.lower() in markers or any(ck.lower() in m for m in markers):
            continue
        first = items[0]
        src_parts = [f"{p}@{r} ({dt})" for p, r, dt in projects]
        text = f"Recurring reflection finding [{ck}]: {first.get('issue') or ck}"
        why = f"{first.get('cause') or ck}; observed in {len(distinct_projs)} projects"
        applies_to = first.get("card") or "pipeline"
        item = learn.propose_lesson(
            text=text,
            why=why,
            applies_to=applies_to,
            source="reflection: " + "; ".join(src_parts),
            found_by="bioflow.reflect",
            lid=lid,
            by="bioflow.reflect",
            origin="reflection",
            root=root,
        )
        proposed.append(item)
        markers.add(lid.lower())
    return proposed
