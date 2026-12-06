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
FILE = "conclusions.yaml"
OUT = Path("results") / "conclusions"


def load(project) -> list[dict]:
    f = Path(project) / FILE
    if not f.exists():
        return []
    data = yaml.safe_load(f.read_text(encoding="utf-8")) or {}
    items = data.get("conclusions") if isinstance(data, dict) else data
    return [c for c in items or [] if isinstance(c, dict)]


def add(project, claim: str, genes: list[str], direction: str, tables: list[str] | None = None,
        cid: str | None = None) -> dict:
    """Append one claim to conclusions.yaml (keeps what is there)."""
    if direction not in ("up", "down"):
        raise ValueError("direction must be 'up' or 'down'")
    if not genes:
        raise ValueError("a claim needs at least one gene")
    items = load(project)
    used = {str(c.get("id")) for c in items}
    n = len(items) + 1
    while not cid and f"c{n}" in used:
        n += 1
    c = {"id": cid or f"c{n}", "claim": claim, "genes": list(genes), "direction": direction}
    if tables:
        c["tables"] = list(tables)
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


def score(claim: dict, tables, alpha: float = ALPHA) -> dict:
    from . import genes as G
    sign = _sign(claim.get("direction", "up"))
    genes = [str(g) for g in claim.get("genes") or []]
    obs = []
    for ds, contrast, df in tables:
        if not _wanted(claim.get("tables"), ds, contrast):
            continue
        col_strs = df["gene"].astype(str).tolist()
        idx = {g.lower(): i for i, g in enumerate(col_strs)}
        lookup = G.build_data_lookup(col_strs)
        for g in genes:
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
            kind = ("support" if same else "against") if sig else ("trend" if same else "opposite_trend")
            obs.append({"gene": g, "dataset": ds, "contrast": contrast, "log2FoldChange": round(lfc, 4),
                        "padj": padj, "kind": kind})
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
    missing = [g for g in genes if not any(o["gene"] == g for o in obs)]
    return {"id": claim.get("id"), "claim": claim.get("claim", ""), "genes": genes,
            "direction": "up" if sign > 0 else "down", "level": level, "label": LABEL[level],
            "support": sup, "against": ag, "missing_genes": missing, "observations": obs}


def check(project, alpha: float = ALPHA, write: bool = True) -> dict:
    project = Path(project)
    tables = _tables(project)
    cards = [score(c, tables, alpha) for c in load(project)]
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
    return f"{o['gene']} {o['dataset']} log2FC {o['log2FoldChange']:+.2f}{p}"


def markdown(res: dict) -> str:
    rows = ["| # | Claim | Evidence | Supported in | Against | Detail |", "|---|---|---|---|---|---|"]
    for c in res["cards"]:
        detail = "; ".join(_fmt_obs(o) for o in c["observations"][:4]) or "-"
        if c["missing_genes"]:
            detail += f"; not in any table: {', '.join(c['missing_genes'])}"
        claim = re.sub(r"\s*\|\s*", " / ", c["claim"])
        rows.append(f"| {c['id']} | {claim} ({c['direction']}) | {c['level']} | {', '.join(c['support']) or '-'} | "
                    f"{', '.join(c['against']) or '-'} | {detail} |")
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
