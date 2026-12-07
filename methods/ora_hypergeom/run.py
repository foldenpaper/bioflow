"""Over-representation of significant features in sets with clusterProfiler::enricher (via official.R).

Hits are split by direction (up, down); the background passed as `universe` is every tested feature.
clusterProfiler keeps only universe features that belong to at least one set (its documented behaviour),
so n_background is that annotated universe; padj is enricher's BH within each direction."""
from __future__ import annotations

import pandas as pd

from bioflow import enrich, methods, rcall
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(de_key="de", sets=None, organism="human", padj=0.05, lfc=0.0, min_size=3, top=10,
                id_col="gene", deduplicate_jaccard=None)


def _odds_ratio(k: int, n_hits: int, set_size: int, n_bg: int) -> float:
    if k == 0 or n_hits == 0 or set_size == 0 or n_bg <= 0:
        return 0.0
    a = float(k)
    b = float(max(n_hits - k, 0))
    c = float(max(set_size - k, 0))
    d = float(max(n_bg - n_hits - set_size + k, 0))
    if b == 0.0 or c == 0.0 or d == 0.0:
        a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    return (a * d) / (b * c)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    if p["sets"] is None:
        raise ValueError("sets are required: {set name: [feature ids]} or a resource name")
    net = enrich.to_net(p["sets"], p["organism"])
    metabolite = p.get("modality", adata.uns.get("modality")) == "metabolomics"
    if metabolite:
        net = net.copy()
        net["target"] = enrich.normalize_metabolite_names(net["target"], p.get("mapping"))
        net = net[net["target"] != ""].drop_duplicates(["source", "target"])
    out = {}
    for group, de in enrich.de_tables(adata, p["de_key"]).items():
        d = de.dropna(subset=["padj"]).copy()
        if metabolite:
            d[p["id_col"]] = enrich.normalize_metabolite_names(d[p["id_col"]], p.get("mapping"))
            d = d[d[p["id_col"]] != ""]
            sort_cols = [c for c in ("padj", "pvalue") if c in d.columns]
            if sort_cols:
                d = d.sort_values(sort_cols, kind="mergesort")
            d = d.drop_duplicates(p["id_col"], keep="first")
            net_use = net
        else:
            net_use = enrich.match_case(net, d[p["id_col"]].astype(str))
        universe = sorted(set(d[p["id_col"]].astype(str)))
        hits = {}
        for direction, mask in (("up", d.log2FoldChange > p["lfc"]), ("down", d.log2FoldChange < -p["lfc"])):
            hits[direction] = sorted(set(d.loc[(d.padj < p["padj"]) & mask, p["id_col"]].astype(str)))
        net_u = net_use[net_use["target"].astype(str).isin(universe)][["source", "target"]].astype(str)
        members_map: dict[str, set[str]] = {str(k): set(v) for k, v in net_u.groupby("source")["target"]}
        if not any(hits.values()) or net_u.empty:
            continue
        r = rcall.call(methods.get("ora_hypergeom"), {"net": net_u.reset_index(drop=True), "universe": universe,
                                                      "hits": hits}, {"min_size": int(p["min_size"])})["tables"]["ora"]
        if r.empty:
            continue
        k = r["Count"].astype(int)
        n_hits = r["GeneRatio"].astype(str).str.split("/").str[1].astype(int)
        set_size = r["BgRatio"].astype(str).str.split("/").str[0].astype(int)
        n_bg = r["BgRatio"].astype(str).str.split("/").str[1].astype(int)
        t = pd.DataFrame({
            "set": r["ID"].astype(str), "direction": r["direction"].astype(str), "overlap": k,
            "set_size": set_size, "n_hits": n_hits, "n_background": n_bg,
            "fold_enrichment": ((k / n_hits) / (set_size / n_bg)).round(6),
            "odds_ratio": [round(float(_odds_ratio(int(a), int(b), int(c), int(e))), 6)
                           for a, b, c, e in zip(k, n_hits, set_size, n_bg)],
            "pvalue": r["pvalue"].astype(float), "padj": r["p.adjust"].astype(float),
            "features": r["geneID"].astype(str).str.replace("/", ";", regex=False),
        })
        t["score"] = t["overlap"] / t["set_size"] * t["direction"].map({"up": 1, "down": -1})
        t = t.sort_values(["padj", "pvalue", "fold_enrichment"], ascending=[True, True, False]).reset_index(drop=True)
        if p.get("deduplicate_jaccard") is not None:
            t = enrich.deduplicate_sets_jaccard(t, members_map, float(p["deduplicate_jaccard"]), set_col="set")
        out[group] = t
        if project is not None:
            suffix = f"_{group}" if group else ""
            t.to_csv(table_path(project, f"ora{suffix}"), index=False)
            top = t.head(p["top"]).assign(term=lambda x: x["set"] + " (" + x["direction"] + ")")
            save_plot_data(top[["term", "score", "padj"]], project, f"ora{suffix}")
    adata.uns["ora"] = out.get("", out)
    return adata
