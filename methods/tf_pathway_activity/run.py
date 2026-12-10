"""Univariate linear model (decoupler ULM) of the DE statistic on weighted regulons / footprints."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

from bioflow import enrich
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(de_key="bulk_de", tf_net="collectri", pathway_net="progeny", organism="human",
                stat="stat", tmin=5, top=12)


def _safe(s):
    return str(s).replace(" ", "_").replace("/", "_")


def run(adata, project=None, **params):
    import decoupler as dc

    p = {**DEFAULTS, **params}
    res = {}
    for kind, src in (("tf_activity", p["tf_net"]), ("pathway_activity", p["pathway_net"])):
        if src is None:
            continue
        net0 = enrich.to_net(src, p["organism"], weighted=True)
        for group, de in enrich.de_tables(adata, p["de_key"]).items():
            v = enrich.stat_frame(de, p["stat"])
            net = enrich.match_case(net0, v.columns)
            if "weight" not in net:
                net["weight"] = 1.0
            es, padj_df = dc.mt.ulm(v, net, tmin=p["tmin"])
            scores = es.iloc[0].to_numpy(dtype=float)
            # decoupler>=2.0 dc.mt.ulm() drops all-zero columns (empty=True) and already applies
            # single-pass BH FDR to its second return value; reconstruct exact two-sided raw
            # Student-t p-values and never apply BH a second time.
            n_var = int(np.count_nonzero(v.iloc[0].to_numpy(dtype=float)))
            df = max(n_var - 2, 1)
            raw_p = 2.0 * stats.t.sf(np.abs(scores), df=df)
            # decoupler's own padj is BH of these p values in float32; recomputing BH with scipy from the
            # float64 p keeps padj >= p exactly (the float32 copy could fall 1e-7 below p and trip the result gate)
            padj = stats.false_discovery_control(raw_p, method="bh") if len(raw_p) else raw_p
            assert np.allclose(padj, padj_df.iloc[0].to_numpy(dtype=float), rtol=1e-4, atol=1e-6), \
                "decoupler ULM padj no longer matches BH of the t-test p values"
            t = pd.DataFrame({
                "source": es.columns,
                "score": scores,
                "pvalue": raw_p,
                "padj": padj,
            })
            t = t.assign(_a=-t["score"].abs()).sort_values(["padj", "pvalue", "_a"]).drop(columns="_a").reset_index(drop=True)
            res.setdefault(kind, {})[group] = t
            if project is not None:
                suffix = f"_{_safe(group)}" if group else ""
                t.to_csv(table_path(project, f"{kind}{suffix}"), index=False)
                top = t.head(p["top"]).rename(columns={"source": "term"})
                save_plot_data(top[["term", "score", "padj"]], project, f"{kind}{suffix}")
    for kind, d in res.items():
        adata.uns[kind] = d[""] if list(d) == [""] else d
    return adata
