"""Result gate: statistical checks that run before a figure or report is made.

Every recipe hands its summary to `guard()` instead of calling its figure function directly.
`check()` reads the plan block (samples, batches, steps), the run summary and the tables in
results/tables/<dataset>/, and returns issues at three levels:

- block  the figure is not drawn and the dataset pauses (an `ask` decision). Hard blocks are
         errors no label can excuse: a DE table without adjusted P values, P values that were not
         corrected, a cell-level test used for a condition claim, a test run with one replicate.
         The options are "fixed, check again" or "drop this dataset". Soft blocks (batch fully
         confounded with condition and no answer yet) also offer "go on, label the caveat".
- warn   the figure is drawn, the caption and the report state the caveat, and the user is told
         (a `notify` decision): two replicates, batch not in the design, unbalanced batches,
         very many DE genes, hits that rest on imputed values, domains that follow condition.
- info   shown in the notebook only (descriptive analysis, cell types skipped for few samples).

The verdict per dataset is written to results/gate/<dataset>.json; the notebook shows it, the
report draft lists the warnings under Limitations, and `report --check` fails while a block is
open. `python -m bioflow gate <project>` re-checks from the files without re-running.
"""
from __future__ import annotations

import json
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from . import decisions, rules
from .decisions import DecisionPending

LEVELS = ("block", "warn", "info")
SAMPLE_LEVEL_DE = {"pseudobulk_deseq2", "bulk_deseq2", "bulk_edger_qlf", "bulk_wilcoxon", "limma_moderated_t"}
SC_MODALITIES = ("scRNA-seq", "snRNA-seq", "spatial")
UNIT_FIELDS = ("donor", "animal", "subject", "individual", "patient", "mouse")
TOO_MANY_DE = 0.5       # share of tested genes with padj < 0.05 that suggests a technical effect
IMPUTED_SHARE = 0.25    # share of significant features that rest mostly on imputed values
IMBALANCE_V = 0.7       # Cramér's V between batch and condition that counts as unbalanced
DIR = "gate"


def _issue(id_, level, en, zh, fix_zh="", hard=False, detail=None):
    return {"id": id_, "level": level, "hard": hard, "en": en, "zh": zh, "fix": fix_zh,
            **({"detail": detail} if detail else {})}


def _tables(project, ds) -> Path:
    return Path(project) / "results" / "tables" / ds


def de_tables(project, ds) -> dict[str, pd.DataFrame]:
    t = _tables(project, ds)
    if not t.exists():
        return {}
    return {f.stem: pd.read_csv(f) for f in sorted(t.glob("de*.csv"))
            if f.stem == "de" or (f.stem.startswith("de_") and f.stem not in {"de_skipped", "de_design"})}


def enrichment_tables(project, ds) -> dict[str, pd.DataFrame]:
    t = _tables(project, ds)
    if not t.exists():
        return {}
    files = sorted({
        *t.glob("gsea*.csv"),
        *t.glob("ora*.csv"),
        *t.glob("tf_activity*.csv"),
        *t.glob("pathway_activity*.csv"),
        *t.glob("phospho_ksea*.csv"),
    })
    # per-sample activity scores (tf_pathway_activity part samples) are display-only, not a test
    return {f.stem: pd.read_csv(f) for f in files if not f.stem.endswith("_per_sample")}


def _contrast_samples(d: dict) -> list[dict]:
    c = d.get("contrast") or {}
    conds = {c.get("treated"), c.get("reference")}
    key = c.get("key", "condition")
    rows = []
    for sample in d.get("samples") or []:
        value = sample.get(key, (sample.get("covariates") or {}).get(key))
        if value in conds and not sample.get("excluded"):
            rows.append({**sample, "condition": value})
    return rows


def _cramers_v(a, b) -> float:
    t = pd.crosstab(pd.Series(a), pd.Series(b)).to_numpy(dtype=float)
    if min(t.shape) < 2:
        return 0.0
    n = t.sum()
    e = t.sum(1, keepdims=True) * t.sum(0, keepdims=True) / n
    chi2 = ((t - e) ** 2 / e).sum()
    return float(np.sqrt(chi2 / (n * (min(t.shape) - 1))))


# ---------------------------------------------------------------- checks

def check_replicates(d, summary, de) -> list[dict]:
    out = []
    reps = summary.get("replicates") or summary.get("sections") or {}
    unit = "sections" if d.get("modality") == "spatial" else "samples"
    tested = []
    for name, t in de.items():
        if {"n_samples_treated", "n_samples_reference"} <= set(t.columns) and len(t):
            tested.append((name, int(min(t["n_samples_treated"].min(), t["n_samples_reference"].min()))))
    if tested:
        name, n = min(tested, key=lambda x: x[1])
        if n < 2:
            out.append(_issue("n1_test", "block",
                              f"A test was run with {n} {unit} in a group ({name}); no variance can be estimated.",
                              f"{name} 有一组只有 {n} 个{'切片' if unit == 'sections' else '样本'}，却做了差异检验，没法估计组内变异。",
                              "把这一步改成“不做”（只描述），或补样本后重跑。", hard=True))
        elif n == 2:
            out.append(_issue("two_reps", "warn",
                              f"Only 2 {unit} in the smallest group; DE results are exploratory.",
                              f"最小组只有 2 个{'切片' if unit == 'sections' else '样本'}，差异结果只能算探索性的。",
                              "图注和报告已标注“探索性”；要下结论需要每组至少 3 个。"))
    elif reps:
        n = min(reps.values())
        if n < 3:
            out.append(_issue("descriptive", "info",
                              f"{n} {unit} in the smallest group: descriptive comparison, no test.",
                              f"最小组 {n} 个，只做描述性比较，没有做统计检验。"))
    return out


def check_confounding(project, d, summary, de) -> list[dict]:
    out = []
    rows = _contrast_samples(d)
    batches = [s.get("batch") for s in rows]
    if len({b for b in batches if b}) < 2:
        return out
    conds = [s["condition"] for s in rows]
    per = {}
    for b, c in zip(batches, conds):
        per.setdefault(b, set()).add(c)
    confounded = all(len(v) == 1 for v in per.values()) and len(set(conds)) > 1
    has_test = bool(de) or (_tables(project, d["id"]) / "composition_test.csv").exists()
    if confounded:
        parent = d.get("source_dataset")
        ans = (
            decisions.find(project, f"{d['id']}:batch_confounded")
            or (decisions.find(project, f"{parent}:batch_confounded") if parent else None)
            or {}
        )
        chosen = ans.get("chosen") if ans.get("status") == "resolved" else None
        if not has_test:
            out.append(_issue("batch_confounded", "warn",
                              "Each batch holds one condition; condition differences may be batch differences.",
                              "每个批次只含一种处理，看到的组间差异可能只是批次差异。",
                              "描述性结果照常出图，图注已写明。"))
        elif chosen in ("proceed", "accept"):
            out.append(_issue("batch_confounded", "warn",
                              "Each batch holds one condition; the DE results may be batch-driven (accepted by the user).",
                              "批次和处理完全重合，差异结果可能来自批次；你已同意继续并标注。"))
        elif chosen == "integrate":
            out.append(_issue("batch_confounded", "warn",
                              "Batches were integrated although each holds one condition; much of the condition "
                              "effect may have been removed.",
                              "批次和处理完全重合但做了整合，处理效应可能被一起抹掉了。"))
        else:
            out.append(_issue("batch_confounded", "block",
                              "Each batch holds one condition and the DE tests cannot separate the two.",
                              "每个批次只含一种处理，差异检验分不清是处理还是批次造成的。",
                              "选“继续并标注”就照常出图并写明风险；或换一个设计平衡的数据集。"))
        return out
    v = _cramers_v(batches, conds)
    if v >= IMBALANCE_V:
        out.append(_issue("batch_imbalanced", "warn",
                          f"Batch and condition are strongly associated (Cramér's V = {v:.2f}).",
                          f"批次和处理高度相关（Cramér's V = {v:.2f}），批次效应可能混进处理效应。",
                          "结果照常出图；可考虑把批次放进设计或做敏感性分析。"))
    design = str(summary.get("design") or "")
    if has_test and "batch" not in design and "Wilcoxon" not in design:
        out.append(_issue("batch_not_modelled", "warn",
                          f"{len(per)} batches hold both conditions but the DE design ({design or '~ condition'}) "
                          "does not include batch.",
                          f"有 {len(per)} 个批次、每个批次都含两种处理，但差异模型（{design or '~ condition'}）没有放批次。",
                          "在 plan.yaml 的 de 参数里加 covariates: [batch] 后重跑。"))
    return out


def _bh_check(p: pd.Series) -> np.ndarray:
    from . import enrich
    return enrich.bh(p.to_numpy(dtype=float))


def _padj_problems(name: str, t: pd.DataFrame, what: str) -> list[dict]:
    out = []
    if "padj" not in t.columns:
        return [_issue("no_padj", "block", f"{name} has no adjusted P values (padj); {what} are uncorrected.",
                       f"{name} 没有校正后的 P 值（padj），{what}没有做多重检验校正。",
                       "用带 BH 校正的方法卡重算这张表。", hard=True, detail=name)]
    if "pvalue" not in t.columns:
        return out
    ok = t[["pvalue", "padj"]].dropna()
    if len(ok) < 2:
        return out
    if (ok["padj"] < ok["pvalue"] - 1e-12).any():
        out.append(_issue("padj_below_p", "block", f"In {name} some padj are smaller than their P value.",
                          f"{name} 里有 padj 比原始 P 值还小，这不是有效的多重校正。",
                          "检查生成这张表的方法卡。", hard=True, detail=name))
    elif (
        np.allclose(ok["padj"], ok["pvalue"], rtol=1e-6, atol=0.0)
        and (ok["pvalue"] < 1).sum() > 1
        and not np.allclose(ok["padj"], _bh_check(ok["pvalue"]), rtol=1e-5, atol=1e-12)
    ):
        out.append(_issue("uncorrected", "block", f"In {name} padj equals the raw P value: no correction was applied.",
                          f"{name} 的 padj 和原始 P 值完全一样，等于没校正。",
                          "用带 BH 校正的方法卡重算这张表。", hard=True, detail=name))
    else:
        s = ok.sort_values("pvalue")["padj"].to_numpy()
        if (np.diff(s) < -1e-9).any():
            out.append(_issue("padj_not_bh", "warn", f"In {name} padj is not monotone in P (not a single BH pass).",
                              f"{name} 的 padj 随 P 值不单调，可能是分批校正的。",
                              "确认校正是在整张表上一次做的。", detail=name))
    return out


def check_multiple_testing(de, enr) -> list[dict]:
    out = []
    for name, t in de.items():
        out += _padj_problems(name, t, "gene-level P values")
    for name, t in enr.items():
        out += _padj_problems(name, t, "gene-set P values")
    seen, merged = {}, []
    for i in out:  # one issue per kind, listing the tables
        if i["id"] in seen:
            seen[i["id"]]["tables"].append(i.get("detail"))
            continue
        i["tables"] = [i.get("detail")]
        seen[i["id"]] = i
        merged.append(i)
    for i in merged:
        if len(i["tables"]) > 1:
            i["en"] += f" ({len(i['tables'])} tables: {', '.join(i['tables'][:4])})"
            i["zh"] += f"（共 {len(i['tables'])} 张表）"
    return merged


def check_pseudoreplication(d, de) -> list[dict]:
    out = []
    if not de:
        return out
    card = rules.card_for(d.get("steps"), "de", None)
    rows = _contrast_samples(d)
    c = d.get("contrast") or {}
    n_planned = {k: sum(s["condition"] == c.get(k) for s in rows) for k in ("treated", "reference")}
    sc = d.get("modality") in SC_MODALITIES
    for name, t in de.items():
        cols = {"n_samples_treated", "n_samples_reference"}
        if sc and (not cols <= set(t.columns) or (card and card not in SAMPLE_LEVEL_DE)):
            out.append(_issue("cell_level_de", "block",
                              f"{name} looks like a cell-level test; condition claims need the sample as the unit.",
                              f"{name} 看起来是按细胞做的检验（伪重复），处理组间结论必须以样本为单位。",
                              "改用 pseudobulk_deseq2（样本 × 细胞类型求和）后重跑。", hard=True, detail=name))
            break
        if cols <= set(t.columns) and len(t) and rows:
            nt, nr = int(t["n_samples_treated"].max()), int(t["n_samples_reference"].max())
            if nt > n_planned["treated"] or nr > n_planned["reference"]:
                out.append(_issue("unit_mismatch", "block",
                                  f"{name} counts {nt} vs {nr} replicates but the plan has "
                                  f"{n_planned['treated']} vs {n_planned['reference']} samples; cells or technical "
                                  "replicates were counted as biological replicates.",
                                  f"{name} 用了 {nt} 对 {nr} 个重复，但方案里只有 {n_planned['treated']} 对 "
                                  f"{n_planned['reference']} 个样本，细胞或技术重复被当成了生物学重复。",
                                  "检查样本表和 sample_key。", hard=True, detail=name))
                break
    fields = [f for f in UNIT_FIELDS if any(s.get(f) for s in rows)]
    if fields:
        f = fields[0]
        per = pd.DataFrame([{"unit": s.get(f), "condition": s["condition"]} for s in rows if s.get(f)])
        dup = per.groupby(["condition", "unit"]).size()
        if (dup > 1).any():
            out.append(_issue("technical_replicates", "warn",
                              f"Several samples come from the same {f}; they are not independent replicates.",
                              f"有多个样本来自同一个{f}，它们不是独立的生物学重复。",
                              f"把同一{f}的样本合并，或在设计里加入{f}。"))
    return out


def check_de_sanity(de, d: dict | None = None, summary: dict | None = None) -> list[dict]:
    out = []
    modality = (d or {}).get("modality", "")
    transcriptome = modality in ("bulk", "bulk RNA-seq", "scRNA-seq", "snRNA-seq")
    planned_genes = int((summary or {}).get("n_genes") or 0)
    for name, t in de.items():
        if "padj" not in t:
            continue
        tested = int(t["padj"].notna().sum())
        sig = int((t["padj"] < 0.05).sum())
        if tested >= 200 and sig / tested > TOO_MANY_DE:
            out.append(_issue("too_many_de", "warn",
                              f"{name}: {sig / tested:.0%} of tested genes are significant, which usually points "
                              "to a technical difference (depth, batch, normalization).",
                              f"{name}：{sig / tested:.0%} 的基因显著，通常提示技术差异（测序深度、批次、标准化）而不是生物学效应。",
                              "看 PCA 和样本相关热图，确认不是批次或文库差异。", detail=name))
        if transcriptome and 0 < tested < 50 and (planned_genes == 0 or planned_genes >= 200):
            out.append(_issue("de_subset_tested", "warn",
                              f"{name}: only {tested} genes were tested; testing a hand-picked subset invalidates "
                              "genome-wide FDR correction.",
                              f"{name}：只检验了 {tested} 个基因；只挑候选基因做检验会破坏全转录组多重校正分母。",
                              "在全量通过表达过滤的基因上计算差异和 BH 校正，再从中提取目标基因。", detail=name))
        elif transcriptome and planned_genes >= 500 and 0 < tested < 0.05 * planned_genes:
            out.append(_issue("de_subset_tested", "warn",
                              f"{name}: only {tested} of {planned_genes} dataset genes ({tested / planned_genes:.1%}) "
                              "were tested; verify expression filtering was not replaced by candidate pre-selection.",
                              f"{name}：{planned_genes} 个基因里只检验了 {tested} 个（{tested / planned_genes:.1%}），请确认未只挑候选基因。",
                              "确认过滤步骤为表达量过滤而非人为挑选候选集。", detail=name))
    return out


def check_ora_background(enr, d: dict | None = None) -> list[dict]:
    out = []
    transcriptome = (d or {}).get("modality", "") in ("bulk", "bulk RNA-seq", "scRNA-seq", "snRNA-seq")
    for name, t in enr.items():
        if not name.startswith("ora") or t.empty or "n_background" not in t.columns:
            continue
        bg = pd.to_numeric(t["n_background"], errors="coerce").dropna()
        if bg.empty:
            continue
        n_bg = int(bg.max())
        hits = pd.to_numeric(t["n_hits"], errors="coerce").dropna() if "n_hits" in t.columns else pd.Series(dtype=float)
        max_hits = int(hits.max()) if len(hits) else 0
        if (n_bg > 0 and max_hits >= 0.85 * n_bg and max_hits >= 10) or (transcriptome and 0 < n_bg < 100):
            out.append(_issue("ora_biased_background", "warn",
                              f"{name}: ORA background has only {n_bg} features (hits={max_hits}); using hits or a "
                              "tiny subset instead of all measured features inflates false positives.",
                              f"{name}：ORA 背景集只有 {n_bg} 个特征（显著集 {max_hits} 个），背景过小或误用显著集会导致大量假阳性。",
                              "把全部进入差异分析的已检出基因/代谢物作为 ORA 背景集。", detail=name))
    return out


def check_modality(d, summary) -> list[dict]:
    out = []
    de = summary.get("de") or {}
    if isinstance(de, dict) and de.get("mostly_imputed"):
        n_sig = de.get("up", 0) + de.get("down", 0)
        if n_sig and de["mostly_imputed"] / n_sig > IMPUTED_SHARE:
            out.append(_issue("imputed_hits", "warn",
                              f"{de['mostly_imputed']} of {n_sig} significant features rest mostly on imputed values.",
                              f"{n_sig} 个显著特征里有 {de['mostly_imputed']} 个主要靠填补值，结论要谨慎。",
                              "报告中把这些特征单列，或用不填补的模型复核。"))
    if summary.get("clusters_follow_condition") and summary.get("de_group") == "domain" and summary.get("de_order"):
        out.append(_issue("domains_follow_condition", "warn",
                          "Expression clusters follow the condition, so DE within a cluster compares unlike spots.",
                          "空间表达簇跟着处理走，簇内比较的其实是不同区域，差异结果偏倚。",
                          "改用解剖分区或梯度分层（gradient）后再比较。"))
    return out


def check(project, d: dict, summary: dict) -> list[dict]:
    ds = d["id"]
    de, enr = de_tables(project, ds), enrichment_tables(project, ds)
    issues = (check_pseudoreplication(d, de) + check_multiple_testing(de, enr) + check_replicates(d, summary, de)
              + check_confounding(project, d, summary, de) + check_de_sanity(de, d, summary)
              + check_ora_background(enr, d) + check_modality(d, summary))
    composition = _tables(project, ds) / "composition_test.csv"
    if composition.exists():
        frame = pd.read_csv(composition)
        issues.extend(_padj_problems("composition_test", frame, "composition tests"))
        for label in ("treated", "reference"):
            col = f"n_samples_{label}"
            maximum = len({s["sample"] for s in _contrast_samples(d) if s["condition"] == d["contrast"][label]})
            if col not in frame or not pd.to_numeric(frame[col], errors="coerce").between(2, max(2, maximum)).all() or maximum < 2:
                issues.append(_issue("composition_replicates", "block", "Invalid biological replicate counts.",
                                     "组成检验的重复数与样本表不符。", hard=True))
                break
    skipped = _tables(project, ds) / "de_skipped.csv"
    if skipped.exists():
        n = len(pd.read_csv(skipped))
        if n:
            issues.append(_issue("groups_skipped", "info", f"{n} groups were not tested (too few samples with cells).",
                                 f"{n} 个细胞类型/分区因样本不够没有做检验（见 de_skipped.csv）。"))
    return issues


# ---------------------------------------------------------------- verdict, decisions, figure

def status_of(issues) -> str:
    lv = {i["level"] for i in issues}
    return "block" if "block" in lv else "warn" if "warn" in lv else "pass"


SLIM = ("modality", "replicates", "sections", "design", "de", "de_group", "de_order", "clusters_follow_condition")


def write(project, ds, issues, summary=None) -> Path:
    f = Path(project) / "results" / DIR / f"{ds}.json"
    f.parent.mkdir(parents=True, exist_ok=True)
    from .decisions import _now
    data = {"dataset": ds, "time": _now(), "status": status_of(issues), "issues": issues,
            "summary": {k: summary[k] for k in SLIM if summary and k in summary}}
    payload = json.dumps(data, indent=2, ensure_ascii=False, default=str)
    with tempfile.NamedTemporaryFile("w", dir=f.parent, encoding="utf-8", delete=False) as stream:
        tmp = Path(stream.name)
        stream.write(payload)
    try:
        tmp.replace(f)
    finally:
        tmp.unlink(missing_ok=True)
    return f


def load_all(project) -> list[dict]:
    d = Path(project) / "results" / DIR
    records = []
    for path in sorted(d.glob("*.json")):
        try:
            record = json.loads(path.read_text(encoding="utf-8"))
            if not isinstance(record, dict) or not isinstance(record.get("issues"), list):
                raise ValueError("missing issues list")
            if any(not isinstance(i, dict) or i.get("level") not in ("block", "warn", "info")
                   for i in record["issues"]):
                raise ValueError("invalid gate issue")
            records.append(record)
        except (OSError, ValueError) as exc:
            message = f"{path.name}: {type(exc).__name__}: {exc}"
            issue = _issue("unreadable_gate", "block", message, "无法读取检查记录 " + message, hard=True)
            records.append({"dataset": path.stem, "status": "block", "issues": [issue]})
    return records


def _options(i) -> list[dict]:
    opts = [{"id": "fix", "label": "Fixed it, check again" if i["hard"] else "Wait, I will fix the data or plan",
             "consequence": "The dataset stays paused; the next run checks again."}]
    if not i["hard"]:
        opts.append({"id": "accept", "label": "Go on and label the caveat",
                     "consequence": "The figure is drawn; caption and report state the problem."})
    opts.append({"id": "drop", "label": "Drop this dataset",
                 "consequence": "It stays in the ledger as excluded; no figure or report section."})
    return opts


def apply(project, d: dict, issues: list[dict]) -> str:
    """Turn issues into decisions. Returns 'pass', 'warn', 'drop'; raises DecisionPending on a block."""
    ds = d["id"]
    pending = None
    for i in issues:
        key = f"{ds}:gate:{i['id']}"
        if i["level"] == "warn":
            decisions.notify(project, key, f"Result check: {i['en']}", i["zh"], dataset=ds, step="09")
            continue
        if i["level"] != "block":
            continue
        old = decisions.find(project, key)
        if old and old.get("status") == "resolved":
            if old["chosen"] == "drop":
                return "drop"
            if old["chosen"] == "accept" and not i["hard"]:
                i.update(level="warn", accepted=True)
                continue
            decisions.reopen(project, key)  # "fix" chosen but the problem is still there
        q = decisions.record(project, key, "ask", f"Result check failed: {i['en']}", i["zh"] + " " + i["fix"],
                             dataset=ds, step="09", options=_options(i), recommended="fix" if i["hard"] else "accept")
        pending = pending or q
    if pending:
        raise DecisionPending(pending)
    return status_of(issues)


def caption_note(issues) -> str:
    w = [i["en"] for i in issues if i["level"] == "warn"]
    return ("Result checks: " + " ".join(w)) if w else ""


def guard(project, d: dict, summary: dict, figure_fn):
    """Check the results, then draw the figure (or pause / drop the dataset)."""
    from . import notebook as nb
    issues = check(project, d, summary)
    try:
        verdict = apply(project, d, issues)
    finally:
        write(project, d["id"], issues, summary)
    summary["gate"] = {"status": status_of(issues), "issues": [i["id"] for i in issues if i["level"] != "info"]}
    if verdict == "drop":
        nb.upsert_dataset(project, d["id"], status="excluded", notes="dropped by the user at the result check")
        summary["dropped"] = True
        return summary
    out = figure_fn(project, d, summary)
    note = caption_note(issues)
    cap = Path(out).with_suffix(".caption.md") if out else None
    if note and cap and cap.exists():
        text = cap.read_text(encoding="utf-8").rstrip()
        cap.write_text(text + " " + note + "\n", encoding="utf-8")
    return summary


def _honor(project, ds, issues):
    """Soft blocks the user already accepted count as warnings."""
    for i in issues:
        q = decisions.find(project, f"{ds}:gate:{i['id']}") or {}
        if i["level"] == "block" and not i["hard"] and q.get("status") == "resolved" and q.get("chosen") == "accept":
            i.update(level="warn", accepted=True)
    return issues


def recheck(project, ds: str | None = None) -> list[dict]:
    """Re-run the checks from plan.yaml, results/summary and tables (no decisions are changed)."""
    from .plan import contrast_blocks, load, plan_path
    if not plan_path(project).exists():
        return []
    plan = load(project)
    out = []
    for d in contrast_blocks(plan):
        if ds and d["id"] != ds:
            continue
        sf = Path(project) / "results" / "summary" / f"{d['id']}.json"
        old = Path(project) / "results" / DIR / f"{d['id']}.json"
        if sf.exists():
            summary = json.loads(sf.read_text(encoding="utf-8"))
        elif old.exists():
            summary = json.loads(old.read_text(encoding="utf-8")).get("summary", {})
        else:
            continue
        eff_d = summary.get("effective_plan") if isinstance(summary.get("effective_plan"), dict) else d
        issues = _honor(project, d["id"], check(project, eff_d, summary))
        write(project, d["id"], issues, summary)
        out.append({"dataset": d["id"], "status": status_of(issues), "issues": issues})
    return out


def open_blocks(project) -> list[str]:
    return [f"{g['dataset']}: {i['en']}" for g in load_all(project) for i in g["issues"] if i["level"] == "block"
            and not i.get("accepted")]


def limitations(project) -> list[str]:
    return [f"- {g['dataset']}: {i['en']}" for g in load_all(project) for i in g["issues"] if i["level"] == "warn"]
