"""结论卡 (conclusion cards): each claim the analysis wants to make, scored against the DE tables.

The agent (or the user) writes claims into `<topic>/conclusions.yaml`:

    conclusions:
    - id: c1
      claim: "Cxcl2 rises in liver macrophages after IR"
      genes: [Cxcl2]
      direction: up              # up | down
      tables: [GSE315482]        # optional: only tables whose dataset or contrast name contains one of these

`check(project)` reads every DE table (`results/tables/**/de_*.csv|tsv`, and imported ones) and, for each gene of
each claim, sorts every table into: support (padj < alpha, same sign), against (padj < alpha, opposite sign),
trend (same sign, not significant or no padj), opposite trend, or absent. The claim's evidence is:

- strong       supported in 2 or more datasets, never significantly against
- moderate     supported in 1 dataset, never significantly against
- weak         only non-significant trends in the claimed direction
- mixed        significant support and significant opposition both exist
- contradicted significant only in the opposite direction
- untested     no table has the gene

Writes `results/conclusions/conclusions.json` and `conclusions.md` (the table the report's section 5 uses), and
`bioflow review` lists contradicted claims as blocks, mixed or untested ones as warnings.
`python -m bioflow report conclude <project> [--add "claim" --genes A B --direction up] [--json]`.
"""
from __future__ import annotations

import json
import re
from datetime import datetime, timezone
from pathlib import Path

import yaml

ALPHA = 0.05
LEVELS = ("strong", "moderate", "weak", "mixed", "contradicted", "untested")
LABEL = {"strong": "强（≥2 个数据集显著支持）", "moderate": "中（1 个数据集显著支持）", "weak": "弱（只有同方向趋势）",
         "mixed": "矛盾（有支持也有显著相反）", "contradicted": "被推翻（只显著相反）", "untested": "没检验（结果表里没有）"}
KINDS = ("de", "composition", "pathway", "multiomics")
CAUSAL_TIERS = ("T1", "T2", "T3", "T4")
TIER_LABEL = {
    "T1": "单队列描述相关",
    "T2": "跨队列/跨组学一致支持",
    "T3": "时序先后或空间邻域限制",
    "T4": "显式微扰/干预因果验证",
}
FILE = "conclusions.yaml"
OUT = Path("results") / "conclusions"


def load(project) -> list[dict]:
    f = Path(project) / FILE
    if not f.exists():
        return []
    data = yaml.safe_load(f.read_text(encoding="utf-8")) or {}
    items = data.get("conclusions") if isinstance(data, dict) else data
    return [c for c in items or [] if isinstance(c, dict)]


def add(project, claim: str, genes: list[str] | None = None, direction: str = "up",
        tables: list[str] | None = None, cid: str | None = None, *,
        kind: str = "de", features: list[str] | None = None,
        design_type: str | None = None, evidence_tier: str | None = None) -> dict:
    """Append one claim to conclusions.yaml (keeps what is there)."""
    if direction not in ("up", "down"):
        raise ValueError("direction must be 'up' or 'down'")
    if kind not in KINDS:
        raise ValueError(f"kind must be one of {KINDS}")
    if evidence_tier is not None and evidence_tier not in CAUSAL_TIERS:
        raise ValueError(f"evidence_tier must be one of {CAUSAL_TIERS}")
    feats = list(features if features is not None else (genes or []))
    if not feats:
        raise ValueError("a claim needs at least one gene or feature")
    items = load(project)
    used = {str(c.get("id")) for c in items}
    n = len(items) + 1
    while not cid and f"c{n}" in used:
        n += 1
    c: dict = {"id": cid or f"c{n}", "claim": claim}
    if kind != "de":
        c["kind"] = kind
        c["features"] = feats
    else:
        c["genes"] = feats
    c["direction"] = direction
    if tables:
        c["tables"] = list(tables)
    if design_type:
        c["design_type"] = str(design_type)
    if evidence_tier:
        c["evidence_tier"] = evidence_tier
    items.append(c)
    f = Path(project) / FILE
    f.write_text(yaml.safe_dump({"conclusions": items}, allow_unicode=True, sort_keys=False), encoding="utf-8")
    return c


def _sign(direction: str) -> int:
    return 1 if str(direction).lower() in ("up", "+", "increase", "上调", "升高") else -1


def _tables(project) -> list[tuple[str, str, object]]:
    """(dataset, contrast, DataFrame) for every DE table, split by dataset."""
    from .report import _de_tables
    out = []
    for key, df in _de_tables(project).items():
        if "_dataset" in df.columns:
            for ds, sub in df.groupby("_dataset", sort=True):
                out.append((str(ds) or key, key, sub))
        else:
            out.append((key, key, df))
    return out


def _wanted(filters, ds: str, contrast: str) -> bool:
    return not filters or any(str(f).lower() in ds.lower() or str(f).lower() in contrast.lower() for f in filters)


def _scan_metric_tables(project, patterns: tuple[str, ...], feat_cols: tuple[str, ...],
                        eff_cols: tuple[str, ...], default_contrast: str) -> list[tuple[str, str, object]]:
    import pandas as pd

    out = []
    tdir = Path(project) / "results" / "tables"
    if not tdir.is_dir():
        return out
    seen_paths = set()
    for pat in patterns:
        for p in sorted(tdir.rglob(pat)):
            if p in seen_paths or p.is_symlink() or not p.is_file():
                continue
            seen_paths.add(p)
            rel = p.relative_to(tdir).parts
            if any(part.startswith("_") for part in rel[:-1]):
                continue
            try:
                df = pd.read_csv(p, sep="\t" if p.suffix.lower() == ".tsv" else ",",
                                 encoding="utf-8-sig", encoding_errors="replace")
            except Exception:  # noqa: BLE001
                continue
            lmap = {str(c).lower(): c for c in df.columns}
            fc = next((lmap[k] for k in feat_cols if k in lmap), None)
            ec = next((lmap[k] for k in eff_cols if k in lmap), None)
            if not fc or not ec:
                continue
            pc = next((lmap[k] for k in ("padj", "fdr", "qvalue", "p_val_adj", "adj.p.val") if k in lmap), None)
            norm = pd.DataFrame({
                "feature": df[fc].astype(str),
                "effect": pd.to_numeric(df[ec], errors="coerce"),
                "padj": pd.to_numeric(df[pc], errors="coerce") if pc else float("nan"),
            }).dropna(subset=["effect"])
            if norm.empty:
                continue
            ds_part = rel[0] if len(rel) > 1 else (p.stem or default_contrast)
            contrast = p.stem
            out.append((ds_part, contrast, norm))
    return out


def _composition_tables(project) -> list[tuple[str, str, object]]:
    return _scan_metric_tables(
        project,
        ("composition_test.csv", "composition_test.tsv"),
        ("cell_type", "celltype", "group", "population", "cluster"),
        ("log2foldchange", "logfc", "effect", "diff", "t", "coef"),
        "composition",
    )


def _pathway_tables(project) -> list[tuple[str, str, object]]:
    return _scan_metric_tables(
        project,
        ("gsea*.csv", "gsea*.tsv", "ora*.csv", "ora*.tsv",
         "pathway_activity*.csv", "pathway_activity*.tsv", "tf_activity*.csv", "tf_activity*.tsv"),
        ("pathway", "term", "source", "set", "name", "geneset"),
        ("nes", "score", "stat", "log2foldchange", "es", "effect"),
        "pathway",
    )


def _multiomics_tables(project) -> list[tuple[str, str, object]]:
    return _scan_metric_tables(
        project,
        ("*concordance*.csv", "*concordance*.tsv", "omics_*.csv", "omics_*.tsv"),
        ("gene", "feature", "protein", "metabolite", "id"),
        ("log2foldchange", "logfc", "r", "rho", "cor", "stat", "effect"),
        "multiomics",
    )


def _infer_causal_tier(claim: dict, kind: str, level: str) -> str | None:
    if level not in ("strong", "moderate"):
        return None
    explicit = claim.get("evidence_tier")
    if explicit in CAUSAL_TIERS:
        return explicit
    dtype = str(claim.get("design_type") or "").strip().lower()
    if dtype == "perturbation":
        return "T4"
    if dtype in ("timecourse", "spatial"):
        return "T3"
    if level == "strong" or kind == "multiomics":
        return "T2"
    return "T1"


def score(claim: dict, tables, alpha: float = ALPHA, *, extra_tables: dict | None = None) -> dict:
    from . import genes as G
    kind = str(claim.get("kind") or "de")
    sign = _sign(claim.get("direction", "up"))
    feats = [str(g) for g in (claim.get("features") or claim.get("genes") or [])]
    obs = []

    if kind == "de":
        for ds, contrast, df in tables:
            if not _wanted(claim.get("tables"), ds, contrast):
                continue
            col_strs = df["gene"].astype(str).tolist()
            idx = {g.lower(): i for i, g in enumerate(col_strs)}
            lookup = G.build_data_lookup(col_strs)
            for g in feats:
                i = idx.get(g.lower())
                if i is None:
                    resolved = G.resolve_symbol(g, lookup)
                    if resolved is not None:
                        i = idx.get(resolved.lower())
                if i is None:
                    continue
                row = df.iloc[i]
                lfc = float(row["log2FoldChange"])
                padj = float(row["padj"]) if "padj" in df.columns and row["padj"] == row["padj"] else None
                same = (lfc > 0) == (sign > 0) and lfc != 0
                sig = padj is not None and padj < alpha
                obs_kind = ("support" if same else "against") if sig else ("trend" if same else "opposite_trend")
                obs.append({"gene": g, "dataset": ds, "contrast": contrast, "log2FoldChange": round(lfc, 4),
                            "padj": padj, "kind": obs_kind})
    else:
        src_tables = (extra_tables or {}).get(kind) or []
        for ds, contrast, df in src_tables:
            if not _wanted(claim.get("tables"), ds, contrast):
                continue
            col_strs = df["feature"].astype(str).tolist()
            idx = {f.lower(): i for i, f in enumerate(col_strs)}
            lookup = G.build_data_lookup(col_strs) if kind == "multiomics" else None
            for feat in feats:
                i = idx.get(feat.lower())
                if i is None and lookup is not None:
                    resolved = G.resolve_symbol(feat, lookup)
                    if resolved is not None:
                        i = idx.get(resolved.lower())
                if i is None:
                    continue
                row = df.iloc[i]
                eff = float(row["effect"])
                padj = float(row["padj"]) if "padj" in df.columns and row["padj"] == row["padj"] else None
                same = (eff > 0) == (sign > 0) and eff != 0
                sig = padj is not None and padj < alpha
                obs_kind = ("support" if same else "against") if sig else ("trend" if same else "opposite_trend")
                obs.append({"gene": feat, "dataset": ds, "contrast": contrast, "log2FoldChange": round(eff, 4),
                            "padj": padj, "kind": obs_kind})

    sup = sorted({o["dataset"] for o in obs if o["kind"] == "support"})
    ag = sorted({o["dataset"] for o in obs if o["kind"] == "against"})
    if sup and ag:
        level = "mixed"
    elif ag:
        level = "contradicted"
    elif len(sup) >= 2:
        level = "strong"
    elif sup:
        level = "moderate"
    elif any(o["kind"] == "trend" for o in obs):
        level = "weak"
    else:
        level = "untested"
    missing = [g for g in feats if not any(o["gene"] == g for o in obs)]
    tier = _infer_causal_tier(claim, kind, level)
    return {"id": claim.get("id"), "kind": kind, "claim": claim.get("claim", ""), "genes": feats,
            "direction": "up" if sign > 0 else "down", "level": level, "causal_tier": tier, "label": LABEL[level],
            "support": sup, "against": ag, "missing_genes": missing, "observations": obs}


def check(project, alpha: float = ALPHA, write: bool = True) -> dict:
    project = Path(project)
    tables = _tables(project)
    extra = {
        "composition": _composition_tables(project),
        "pathway": _pathway_tables(project),
        "multiomics": _multiomics_tables(project),
    }
    cards = [score(c, tables, alpha, extra_tables=extra) for c in load(project)]
    res = {"time": datetime.now(timezone.utc).isoformat(timespec="seconds"), "alpha": alpha,
           "tables": sorted({f"{d}/{c}" for d, c, _ in tables}), "cards": cards,
           "counts": {lv: sum(1 for c in cards if c["level"] == lv) for lv in LEVELS}}
    if write and cards:
        d = project / OUT
        d.mkdir(parents=True, exist_ok=True)
        (d / "conclusions.json").write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")
        (d / "conclusions.md").write_text(markdown(res), encoding="utf-8")
    return res


def _fmt_obs(o) -> str:
    p = f", padj {o['padj']:.2g}" if o.get("padj") is not None else ""
    return f"{o['gene']} {o['dataset']} effect {o['log2FoldChange']:+.2f}{p}"


def markdown(res: dict) -> str:
    rows = ["| # | Claim | Evidence | Tier | Supported in | Against | Detail |", "|---|---|---|---|---|---|---|"]
    for c in res["cards"]:
        detail = "; ".join(_fmt_obs(o) for o in c["observations"][:4]) or "-"
        if c["missing_genes"]:
            detail += f"; not in any table: {', '.join(c['missing_genes'])}"
        claim = re.sub(r"\s*\|\s*", " / ", c["claim"])
        rows.append(f"| {c['id']} | {claim} ({c['direction']}) | {c['level']} | {c.get('causal_tier') or '-'} | "
                    f"{', '.join(c['support']) or '-'} | {', '.join(c['against']) or '-'} | {detail} |")
    return "\n".join(rows) + f"\n\nSignificant = padj < {res['alpha']}. Evidence: " + \
        "; ".join(f"{k} = {v}" for k, v in LABEL.items()) + "\n"


def text(res: dict) -> str:
    if not res["cards"]:
        return f"没有结论卡：在 {FILE} 里写，或 `bioflow report conclude <项目> --add \"结论\" --genes A B --direction up`"
    out = []
    for c in res["cards"]:
        out.append(f"{c['id']} [{c['level']}] {c['claim']}（{c['direction']}）")
        out.append(f"    支持：{', '.join(c['support']) or '-'}；相反：{', '.join(c['against']) or '-'}"
                   + (f"；表里没有：{', '.join(c['missing_genes'])}" if c["missing_genes"] else ""))
    return "\n".join(out)
