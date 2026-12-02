"""Over-representation of significant features in sets (hypergeometric, background = all tested)."""
from __future__ import annotations

import pandas as pd
from scipy.stats import hypergeom

from bioflow import enrich
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(de_key="de", sets=None, organism="human", padj=0.05, lfc=0.0, min_size=3, top=10,
                id_col="gene")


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
        universe = set(d[p["id_col"]].astype(str))
        n = len(universe)
        rows = []
        for direction, mask in (("up", d.log2FoldChange > p["lfc"]), ("down", d.log2FoldChange < -p["lfc"])):
            hits = set(d.loc[(d.padj < p["padj"]) & mask, p["id_col"]].astype(str))
            for s, members in net_use.groupby("source")["target"]:
                m = set(map(str, members)) & universe
                if len(m) < p["min_size"]:
                    continue
                k = len(m & hits)
                pv = hypergeom.sf(k - 1, n, len(m), len(hits)) if k else 1.0
                rows.append({"set": s, "direction": direction, "overlap": k, "set_size": len(m),
                             "n_hits": len(hits), "pvalue": pv,
                             "features": ";".join(sorted(m & hits))})
        t = pd.DataFrame(rows)
        if t.empty:
            continue
        t["padj"] = enrich.bh(t["pvalue"])
        t["score"] = t["overlap"] / t["set_size"] * t["direction"].map({"up": 1, "down": -1})
        t = t.sort_values(["padj", "pvalue"]).reset_index(drop=True)
        out[group] = t
        if project is not None:
            suffix = f"_{group}" if group else ""
            t.to_csv(table_path(project, f"ora{suffix}"), index=False)
            top = t.head(p["top"]).assign(term=lambda x: x["set"] + " (" + x["direction"] + ")")
            save_plot_data(top[["term", "score", "padj"]], project, f"ora{suffix}")
    adata.uns["ora"] = out.get("", out)
    return adata
