"""Shared helpers for enrichment cards: gene-set networks, BH, the per-contrast statistic vector."""
from __future__ import annotations

import numpy as np
import pandas as pd

ORGANISM = {"mus musculus": "mouse", "mouse": "mouse", "homo sapiens": "human", "human": "human",
            "rattus norvegicus": "rat", "rat": "rat"}


def organism_name(org: str | None) -> str:
    return ORGANISM.get(str(org or "human").strip().lower(), "human")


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


def to_net(sets, organism: str | None = None, weighted: bool = False) -> pd.DataFrame:
    """{set: [genes]} or {source: {target: weight}} or a decoupler resource name -> source/target[/weight]."""
    import decoupler as dc

    if isinstance(sets, pd.DataFrame):
        return sets
    if isinstance(sets, str):
        org = organism_name(organism)
        if sets == "hallmark":
            net = dc.op.hallmark(organism=org)
        elif sets == "collectri":
            net = dc.op.collectri(organism=org)
        elif sets == "progeny":
            net = dc.op.progeny(organism=org)
        else:
            raise ValueError(f"unknown gene-set resource {sets!r}: hallmark, collectri, progeny or a dict")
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
