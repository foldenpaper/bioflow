"""Shared helpers for enrichment cards: gene-set networks, BH, the per-contrast statistic vector."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ORGANISM = {"mus musculus": "mouse", "mouse": "mouse", "homo sapiens": "human", "human": "human",
            "rattus norvegicus": "rat", "rat": "rat"}


def organism_name(org: str | None) -> str:
    if org is None or not str(org).strip():
        return "human"
    s = str(org).strip().lower()
    if s in ORGANISM:
        return ORGANISM[s]
    base = s.split("(")[0].strip()
    if base in ORGANISM:
        return ORGANISM[base]
    raise ValueError(
        f"unsupported organism {org!r} for built-in gene-set resources "
        "(supported: human, mouse, rat; pass explicit dict, library:<id>, or .gmt for other organisms)"
    )


def genesets_label(gs, *, full: bool = False, base=None, sha: str | None = None) -> str:
    """Human-readable label for plan ``enrichment.gene_sets`` shared across reports and captions."""
    if gs == "hallmark":
        return "MSigDB Hallmark" if full else "Hallmark gene sets"
    if isinstance(gs, str) and gs.startswith(("library:", "lib:")):
        from . import library, provenance
        try:
            rid, wanted = library._parse_ref(gs)
        except ValueError:
            rid, wanted = gs.split(":", 1)[1].split("/", 1)[0], []
        title = rid
        short_sha = str(sha).strip()[:8] if sha else ""
        try:
            res = library.get_resource(rid, base=base)
            title = res.get("title") or rid
            if not short_sha:
                src_f = None
                rdir = library._safe_resource_dir(base, rid)
                jf = rdir / "genesets.json"
                if jf.is_file() and not jf.is_symlink():
                    src_f = jf
                else:
                    src_f = library.safe_gmt_file(rid, base=base)
                if src_f is not None:
                    short_sha = provenance.sha256(src_f)[:8]
        except Exception:  # noqa: BLE001
            pass
        if full:
            suffix = f" ({short_sha})" if short_sha else ""
            sub = f"/{','.join(wanted)}" if wanted else ""
            return f"library {title}{sub}{suffix}"
        return f"{title} gene sets"
    return "plan gene sets" if full else "gene sets"


def bh(p) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    q = p[ok]
    if not q.size:
        return out
    order = np.argsort(q)
    ranked = q[order] * len(q) / np.arange(1, len(q) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    res = np.empty_like(q)
    res[order] = np.minimum(ranked, 1)
    out[ok] = res
    return out


def to_net(sets, organism: str | None = None, weighted: bool = False, base=None) -> pd.DataFrame:
    """{set: [genes]}, {source: {target: weight}}, library:<id>[/<set>], .gmt path, or decoupler resource -> source/target[/weight]."""
    if isinstance(sets, pd.DataFrame):
        return sets
    if isinstance(sets, Path):
        if not sets.is_file():
            raise FileNotFoundError(f"gene-set file not found: {sets}")
        from . import library, provenance
        provenance.note_input(sets)
        return to_net(library.parse_geneset_file(sets), organism=organism, weighted=weighted, base=base)
    if isinstance(sets, str):
        if sets.startswith(("library:", "lib:")):
            from . import library, provenance
            loaded = library.load_genesets(sets, base=base)
            rid, _ = library._parse_ref(sets)
            src_file = None
            try:
                rdir = library._safe_resource_dir(base, rid)
                jf = rdir / "genesets.json"
                if jf.is_file() and not jf.is_symlink():
                    src_file = jf
            except (FileNotFoundError, ValueError):
                src_file = None
            if src_file is None:
                src_file = library.safe_gmt_file(rid, base=base)
            if src_file is not None:
                provenance.note_input(src_file, url=sets, resource_id=rid)
            return to_net(loaded, organism=organism, weighted=weighted, base=base)
        if sets.lower().endswith(".gmt") and Path(sets).is_file():
            from . import library, provenance
            p = Path(sets)
            provenance.note_input(p)
            return to_net(library.parse_geneset_file(p), organism=organism, weighted=weighted, base=base)
        import decoupler as dc

        org = organism_name(organism)
        if sets == "hallmark":
            net = dc.op.hallmark(organism=org)
        elif sets == "collectri":
            net = dc.op.collectri(organism=org)
        elif sets == "progeny":
            net = dc.op.progeny(organism=org)
        else:
            raise ValueError(
                f"unknown gene-set resource {sets!r}: hallmark, collectri, progeny, library:<id>, a .gmt path, or a dict"
            )
        return net
    rows = []
    for s, genes in sets.items():
        if isinstance(genes, dict):
            rows += [(s, g, float(w)) for g, w in genes.items()]
        else:
            rows += [(s, g, 1.0) for g in genes]
    net = pd.DataFrame(rows, columns=["source", "target", "weight"])
    return net if weighted else net[["source", "target"]]


def match_case(net: pd.DataFrame, genes) -> pd.DataFrame:
    """Map net targets onto the data's gene names case-insensitively (human sets on mouse symbols)."""
    upper = {str(g).upper(): g for g in genes}
    net = net.copy()
    net["target"] = net["target"].map(lambda g: upper.get(str(g).upper(), g))
    return net.drop_duplicates(["source", "target"])


def stat_frame(de: pd.DataFrame, stat: str = "stat", name: str = "contrast") -> pd.DataFrame:
    d = de.dropna(subset=[stat]).drop_duplicates("gene")
    return pd.DataFrame([d[stat].values], index=[name], columns=d["gene"].astype(str).values)


def de_tables(adata, de_key: str) -> dict:
    """{group: DE table}; a single table becomes {'': table}."""
    de = adata.uns.get(de_key)
    if de is None:
        raise ValueError(f"uns['{de_key}'] has no DE result; run a DE card first")
    return dict(de) if isinstance(de, dict) else {"": de}


def _sorted_stats(stats: pd.Series) -> pd.Series:
    s = pd.to_numeric(pd.Series(stats), errors="coerce").dropna()
    s.index = s.index.astype(str)
    s = s[~s.index.duplicated(keep="first")]
    order = np.argsort(-s.to_numpy(dtype=float), kind="mergesort")
    return s.iloc[order]


def running_enrichment(stats: pd.Series, genes, weight: float = 1.0) -> dict:
    """Exact Subramanian weighted KS running enrichment score, curve vertices, hit ticks, and leading edge."""
    s = _sorted_stats(stats)
    n = len(s)
    in_set = {str(g) for g in genes}
    hits = np.flatnonzero(s.index.isin(in_set))
    if n == 0 or len(hits) == 0 or len(hits) == n:
        ranks = [0, n] if n > 0 else [0]
        es_vals = [0.0] * len(ranks)
        return {
            "es": 0.0,
            "n_genes": int(len(hits)),
            "n_total": int(n),
            "leading_edge": [],
            "curve": pd.DataFrame({"rank": ranks, "es": es_vals}),
            "ticks": (hits + 1).astype(int),
        }
    vals_arr = np.abs(s.to_numpy(dtype=float)[hits]) ** float(weight)
    nr = float(vals_arr.sum())
    p_hit = vals_arr / nr if nr > 0 else np.full(len(hits), 1.0 / len(hits), dtype=float)
    miss_step = 1.0 / (n - len(hits))
    cum_hit = np.cumsum(p_hit)
    cum_hit_before = np.concatenate(([0.0], cum_hit[:-1]))
    misses_before = hits - np.arange(len(hits))
    es_before = cum_hit_before - misses_before * miss_step
    es_after = cum_hit - misses_before * miss_step

    i_pos = int(np.argmax(es_after))
    max_pos = float(es_after[i_pos])
    i_neg = int(np.argmin(es_before))
    min_neg = float(es_before[i_neg])
    if max_pos >= abs(min_neg):
        es = max_pos
        leading_edge = s.index[hits[: i_pos + 1]].tolist()
    else:
        es = min_neg
        leading_edge = s.index[hits[i_neg:]][::-1].tolist()

    ranks, curve_es, last = [0], [0.0], 0
    for i, h in enumerate(hits):
        r_prev, r_cur = int(h), int(h) + 1
        if r_prev > last:
            ranks.append(r_prev)
            curve_es.append(float(es_before[i]))
        ranks.append(r_cur)
        curve_es.append(float(es_after[i]))
        last = r_cur
    if last < n:
        ranks.append(n)
        curve_es.append(0.0)
    return {
        "es": float(es),
        "n_genes": int(len(hits)),
        "n_total": int(n),
        "leading_edge": leading_edge,
        "curve": pd.DataFrame({"rank": ranks, "es": curve_es}),
        "ticks": (hits + 1).astype(int),
    }


def rank_profile(stats: pd.Series, n_bins: int = 200) -> pd.DataFrame:
    """Binned descending gene-ranking statistics for GSEA rank gradient bars."""
    s = _sorted_stats(stats)
    n = len(s)
    if n == 0:
        return pd.DataFrame(columns=["rank", "stat", "n_genes"])
    k = min(max(int(n_bins), 2), n)
    vals = s.to_numpy(dtype=float)
    rows = [(float(idx.mean() + 1.0), float(vals[idx].mean()), int(n)) for idx in np.array_split(np.arange(n), k)]
    return pd.DataFrame(rows, columns=["rank", "stat", "n_genes"])
