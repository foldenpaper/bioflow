"""Pre-ranked GSEA (decoupler) on the DE statistic of each contrast / group."""
from __future__ import annotations

import pandas as pd

from bioflow import enrich
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(de_key="bulk_de", gene_sets="hallmark", organism="human", stat="stat", tmin=10,
                top=10, times=1000, seed=0)


def _safe(s):
    return str(s).replace(" ", "_").replace("/", "_")


def run(adata, project=None, **params):
    import decoupler as dc

    p = {**DEFAULTS, **params}
    out = {}
    net0 = enrich.to_net(p["gene_sets"], p["organism"])
    for group, de in enrich.de_tables(adata, p["de_key"]).items():
        v = enrich.stat_frame(de, p["stat"])
        net = enrich.match_case(net0, v.columns)[["source", "target"]]
        es, pv = dc.mt.gsea(v, net, tmin=p["tmin"], times=p["times"], seed=p["seed"])
        size = net[net["target"].isin(set(v.columns))].groupby("source").size()
        t = pd.DataFrame({"set": es.columns, "score": es.iloc[0].values, "pvalue": pv.iloc[0].values})
        t["padj"] = enrich.bh(t["pvalue"])
        t["n_genes"] = t["set"].map(size).fillna(0).astype(int)
        t = t.assign(_a=-t["score"].abs()).sort_values(["padj", "pvalue", "_a"]).drop(columns="_a").reset_index(drop=True)
        out[group] = t
        if project is not None:
            suffix = f"_{_safe(group)}" if group else ""
            t.to_csv(table_path(project, f"gsea{suffix}"), index=False)
            top = t.head(p["top"]).rename(columns={"set": "term"})
            save_plot_data(top[["term", "score", "padj"]], project, f"gsea{suffix}")
    adata.uns["gsea"] = out if len(out) > 1 or "" not in out else out[""]
    return adata
