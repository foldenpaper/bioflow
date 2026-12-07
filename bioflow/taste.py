"""Top-journal scientific taste audit: acceptance criteria, Bayesian orthogonal scoring,
evidence double-counting guard, and de-jargoned blind abstract evaluation.
"""
from __future__ import annotations

import json
import math
import re
from pathlib import Path

import numpy as np

JOURNAL_CRITERIA = (
    {
        "id": "new_avenue",
        "en": "Opens a genuinely new avenue or conceptual angle (not mechanical grid scanning)",
        "zh": "是否开辟了新的思路、角度或维度跃迁，而非已知地图上的机械扫描",
    },
    {
        "id": "critical_problem",
        "en": "Addresses a critical bottleneck rather than an incremental gap",
        "zh": "解决的是否是领域关键瓶颈真问题，而非边缘补丁",
    },
    {
        "id": "impactful_method",
        "en": "Produces a framework, invariant, or principle transferable beyond one dataset",
        "zh": "产出的方法、机制闭环或规律是否具备跨体系迁移价值",
    },
    {
        "id": "interest",
        "en": "Delivers counter-intuitive insight, comprehensibility, visual clarity, and strong progress",
        "zh": "是否兼具反直觉洞察、清晰可理解度、强视觉锚点与推进感",
    },
)

ORTHOGONAL_DIMS = (
    "problem_significance",
    "mechanistic_rigor",
    "generality_robustness",
    "narrative_visual_impact",
)

# PLACEHOLDERS, not estimates. Nobody fitted these numbers to accept/reject outcomes, so they only
# give a relative ordering of score profiles. bayesian_score() returns a probability only when the
# caller passes an lr_table fitted with fit_lr_table() on labelled records (and checked with
# evaluate_calibration()); with these placeholders it reports `calibrated: False` and no probability.
PLACEHOLDER_PRIOR = 0.10
PLACEHOLDER_LR: dict[str, dict[int, float]] = {
    dim: {1: 0.25, 2: 0.55, 3: 1.00, 4: 2.20, 5: 4.50}
    for dim in ORTHOGONAL_DIMS
}

HYPE_PATTERNS = (
    r"\bgroundbreaking\b",
    r"\bnovel\s+insights?\b",
    r"\bcomprehensive(?:ly)?\b",
    r"\bfirst\s+(?:study\s+)?to\s+our\s+knowledge\b",
    r"\bcutting-?edge\b",
    r"\bunprecedented\b",
    r"\bparadigm-?shifting\b",
    r"\blandscape\b",
    r"\breveals?\s+for\s+the\s+first\s+time\b",
    r"\bbreakthrough\b",
)
_HYPE_RE = re.compile("|".join(HYPE_PATTERNS), re.I)

_CRITERIA_SIGNAL = {
    "gap": re.compile(r"\b(gap|bottleneck|unknown|remained?\s+unclear|unexplored|paradox|contradict\w*|limitation|however|yet)\b", re.I),
    "mechanism": re.compile(r"\b(mechanis\w*|inhibit\w*|activat\w*|knockout|perturbat\w*|mediat\w*|pathway|axis|revers\w*|switch|threshold)\b", re.I),
    "transferability": re.compile(r"\b(cohort|independent|validat\w*|cross-species|conserved|framework|generaliz\w*|benchmark|therapeutic)\b", re.I),
    "limitations": re.compile(r"\b(limitation|caveat|exploratory|associative|observational|confound\w*|cannot\s+rule\s+out|hypothesis)\b", re.I),
}

_OBS_FAMILIES = {"de", "ora", "gsea", "ppi", "wgcna", "survival", "expression", "cor", "correlation"}


def fit_lr_table(records: list[dict], dims: tuple[str, ...] = ORTHOGONAL_DIMS, smoothing: float = 1.0) -> dict:
    """Estimate Laplace-smoothed empirical LR(dim, score) = P(score | y=1) / P(score | y=0)."""
    if smoothing <= 0:
        raise ValueError("smoothing must be > 0")
    pos = [r for r in records if int(r.get("label", 0)) == 1]
    neg = [r for r in records if int(r.get("label", 0)) == 0]
    if not pos or not neg:
        raise ValueError("fit_lr_table needs at least one positive (label=1) and one negative (label=0) record")
    table: dict[str, dict[int, float]] = {}
    for d in dims:
        table[d] = {}
        p_counts = {s: smoothing for s in range(1, 6)}
        n_counts = {s: smoothing for s in range(1, 6)}
        for r in pos:
            val = (r.get("scores") or {}).get(d)
            if val is not None and int(val) in p_counts:
                p_counts[int(val)] += 1.0
        for r in neg:
            val = (r.get("scores") or {}).get(d)
            if val is not None and int(val) in n_counts:
                n_counts[int(val)] += 1.0
        p_tot = sum(p_counts.values())
        n_tot = sum(n_counts.values())
        for s in range(1, 6):
            p_s = p_counts[s] / p_tot
            n_s = n_counts[s] / n_tot
            table[d][s] = round(p_s / max(n_s, 1e-12), 6)
    return table


def check_collinearity(records: list[dict], dims: tuple[str, ...] | None = None, threshold: float = 0.70) -> list[dict]:
    """Flag pairs of scoring dimensions whose Pearson |r| >= threshold (evidence double-counting risk)."""
    if not records:
        return []
    use_dims = list(dims or sorted({k for r in records for k in (r.get("scores") or {})}))
    flagged: list[dict] = []
    for idx_a in range(len(use_dims)):
        for idx_b in range(idx_a + 1, len(use_dims)):
            da, db = use_dims[idx_a], use_dims[idx_b]
            pairs = [
                (float(r["scores"][da]), float(r["scores"][db]))
                for r in records
                if isinstance(r.get("scores"), dict) and da in r["scores"] and db in r["scores"]
            ]
            if len(pairs) < 3:
                continue
            xs = np.array([p[0] for p in pairs], dtype=float)
            ys = np.array([p[1] for p in pairs], dtype=float)
            if np.std(xs) == 0 or np.std(ys) == 0:
                continue
            r = float(np.corrcoef(xs, ys)[0, 1])
            if abs(r) >= threshold:
                flagged.append({"dim_a": da, "dim_b": db, "r": round(r, 4)})
    return flagged


def detect_evidence_double_counting(evidence_items: list[dict]) -> list[str]:
    """Flag multiple observational outputs derived from the same dataset/matrix counted as independent support."""
    by_ds: dict[str, list[str]] = {}
    for it in evidence_items or []:
        if not isinstance(it, dict):
            continue
        ds = str(it.get("dataset") or "").strip()
        kind = str(it.get("kind") or it.get("type") or "").strip().lower()
        if ds and kind in _OBS_FAMILIES:
            by_ds.setdefault(ds, []).append(kind)
    warnings: list[str] = []
    for ds, kinds in sorted(by_ds.items()):
        uniq = sorted(set(kinds))
        if len(uniq) >= 2:
            warnings.append(
                f"evidence_double_counting ({ds}): {', '.join(uniq)} derive from the same observational matrix; "
                "treat as 1 corroborated line rather than multiple independent proofs"
            )
    return warnings


def bayesian_score(
    scores: dict[str, int],
    *,
    prior: float | None = None,
    lr_table: dict | None = None,
    evidence_items: list[dict] | None = None,
) -> dict:
    """Combine integer 1-5 dimension scores by likelihood ratios.

    Without ``lr_table`` the placeholder LRs are used and the result is uncalibrated: it carries
    ``calibrated: False``, ``posterior_prob: None`` and only ``log_lr_sum`` (a relative score for
    ranking drafts against each other). With a fitted ``lr_table`` (from ``fit_lr_table``) and a
    ``prior`` it also returns posterior odds and probability.
    """
    calibrated = lr_table is not None
    if prior is None:
        prior = PLACEHOLDER_PRIOR
    elif not 0.0 < float(prior) < 1.0:
        raise ValueError("prior must lie strictly in (0, 1)")
    table = lr_table if calibrated else PLACEHOLDER_LR
    lr_used: dict[str, float] = {}
    clean_scores: dict[str, int] = {}
    log_lr = 0.0
    for dim, raw in scores.items():
        if isinstance(raw, bool) or not isinstance(raw, int) or not 1 <= raw <= 5:
            raise ValueError(f"score for {dim!r} must be an integer in 1..5 (got {raw!r})")
        clean_scores[dim] = raw
        dim_map = table.get(dim)
        if dim_map is None:
            if calibrated:
                raise ValueError(f"lr_table has no fitted entry for dimension {dim!r}")
            dim_map = PLACEHOLDER_LR[ORTHOGONAL_DIMS[0]]
        lr = float(dim_map.get(raw, dim_map.get(str(raw), 1.0)))
        if lr <= 0:
            raise ValueError(f"lr_table entry for {dim!r}={raw} must be > 0")
        lr_used[dim] = round(lr, 6)
        log_lr += math.log(lr)
    weakest = min(clean_scores, key=lambda k: (clean_scores[k], lr_used[k])) if clean_scores else None
    out: dict = {
        "calibrated": calibrated,
        "lr_source": "fitted" if calibrated else "placeholder",
        "scores": clean_scores,
        "lrs": lr_used,
        "log_lr_sum": round(log_lr, 6),
        "weakest_dim": weakest,
        "posterior_odds": None,
        "posterior_prob": None,
        "double_counting_warnings": detect_evidence_double_counting(evidence_items or []),
    }
    if calibrated:
        prior_odds = float(prior) / (1.0 - float(prior))
        odds = prior_odds * math.exp(log_lr)
        out.update(
            prior_prob=round(float(prior), 6),
            prior_odds=round(prior_odds, 6),
            posterior_odds=round(odds, 6),
            posterior_prob=round(odds / (1.0 + odds), 6),
        )
    else:
        out["note"] = ("uncalibrated: placeholder likelihood ratios, not fitted to outcomes; "
                       "log_lr_sum only ranks drafts against each other and is not an acceptance probability")
    return out


def evaluate_calibration(records: list[dict], lr_table: dict, *, prior: float = PLACEHOLDER_PRIOR) -> dict:
    """Evaluate Brier score, mean posteriors, and Mann-Whitney ROC-AUC on holdout labeled records."""
    pos_probs: list[float] = []
    neg_probs: list[float] = []
    sq_errs: list[float] = []
    for r in records:
        y = int(r.get("label", 0))
        prob = bayesian_score(r.get("scores") or {}, prior=prior, lr_table=lr_table)["posterior_prob"]
        sq_errs.append((prob - y) ** 2)
        (pos_probs if y == 1 else neg_probs).append(prob)
    brier = float(np.mean(sq_errs)) if sq_errs else 0.0
    auc = None
    if pos_probs and neg_probs:
        wins = 0.0
        for p in pos_probs:
            for n in neg_probs:
                wins += 1.0 if p > n else (0.5 if p == n else 0.0)
        auc = wins / (len(pos_probs) * len(neg_probs))
    return {
        "n": len(records),
        "brier": round(brier, 6),
        "mean_pos": round(float(np.mean(pos_probs)), 6) if pos_probs else None,
        "mean_neg": round(float(np.mean(neg_probs)), 6) if neg_probs else None,
        "roc_auc": round(float(auc), 6) if auc is not None else None,
    }


def _resolve_source_text(source: str | Path) -> tuple[Path | None, str, str]:
    p = Path(source)
    if p.is_dir():
        from . import paper
        if paper.exists(p):
            vp = paper.version_path(p)
            return p, str(vp.relative_to(p)), vp.read_text(encoding="utf-8")
        rep = p / "report" / "report.md"
        if rep.is_file():
            return p, "report/report.md", rep.read_text(encoding="utf-8")
        pl = p / "plan.md"
        if pl.is_file():
            return p, "plan.md", pl.read_text(encoding="utf-8")
        raise FileNotFoundError(f"no paper version, report/report.md, or plan.md found in {p}")
    if p.is_file():
        return None, p.name, p.read_text(encoding="utf-8")
    return None, "text", str(source)


def _strip_for_blind_audit(text: str) -> str:
    cleaned = re.sub(r"<!--.*?-->", " ", text, flags=re.S)
    cleaned = re.sub(r"\[@[^\]]+\]", "", cleaned)
    cleaned = _HYPE_RE.sub("", cleaned)
    cleaned = re.sub(r"\(\s*n\s*=\s*[\d,]+\s*(?:samples?|patients?|mice|donors?)?\s*\)", "", cleaned, flags=re.I)
    cleaned = re.sub(r"[ \t]{2,}", " ", cleaned)
    return "\n".join(line.strip() for line in cleaned.splitlines() if line.strip())


def blind_abstract_audit(
    source: str | Path,
    *,
    scores: dict[str, int] | None = None,
    prior: float | None = None,
    lr_table: dict | None = None,
    save: bool = False,
) -> dict:
    """Run hype stripping, 4-criteria signal check, and optional Bayesian scoring."""
    proj, src_label, raw = _resolve_source_text(source)
    hits = [m.group(0) for m in _HYPE_RE.finditer(raw)]
    words = max(1, len(re.findall(r"\b\w+\b", raw)))
    coverage = {k: bool(pat.search(raw)) for k, pat in _CRITERIA_SIGNAL.items()}
    audit: dict = {
        "source": src_label,
        "criteria": JOURNAL_CRITERIA,
        "word_count": words,
        "hype_hits": hits,
        "hype_per_1k_words": round(1000.0 * len(hits) / words, 2),
        "coverage_signals": coverage,
        "missing_signals": [k for k, ok in coverage.items() if not ok],
        "blind_text": _strip_for_blind_audit(raw)[:4000],
    }
    if scores:
        audit["bayesian"] = bayesian_score(scores, prior=prior, lr_table=lr_table)
    if save and proj is not None:
        rdir = proj / "results" / "review"
        rdir.mkdir(parents=True, exist_ok=True)
        (rdir / "taste_audit.json").write_text(json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf-8")
        (rdir / "taste_audit.md").write_text(format_text(audit) + "\n", encoding="utf-8")
    return audit


def format_text(audit: dict) -> str:
    lines = [
        f"# Taste Audit ({audit.get('source', 'text')})",
        "",
        f"- Words: {audit.get('word_count', 0)} · Hype phrases: {len(audit.get('hype_hits') or [])} "
        f"({audit.get('hype_per_1k_words', 0)} / 1k words)",
    ]
    if audit.get("hype_hits"):
        lines.append("- Hype hits: " + ", ".join(sorted(set(audit["hype_hits"]))))
    if audit.get("missing_signals"):
        lines.append("- Missing narrative signals: " + ", ".join(audit["missing_signals"]))
    bayes = audit.get("bayesian")
    if bayes and bayes.get("calibrated"):
        lines.append(
            f"- Bayesian posterior (fitted LRs): {bayes['posterior_prob']:.3f} "
            f"(odds {bayes['posterior_odds']:.3f}, prior {bayes['prior_prob']:.2f}, weakest={bayes['weakest_dim']})"
        )
    elif bayes:
        lines.append(
            f"- Score profile (UNCALIBRATED, placeholder LRs, not a probability): "
            f"log-LR sum {bayes['log_lr_sum']:+.2f}, weakest={bayes['weakest_dim']}"
        )
    lines.extend(["", "## De-jargoned Blind Text (excerpt)", "", audit.get("blind_text", "")[:1200]])
    return "\n".join(lines)
