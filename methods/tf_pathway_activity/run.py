"""Univariate linear model (decoupler ULM) of the DE statistic on weighted regulons / footprints."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

from bioflow import enrich, methods
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(de_key="bulk_de", tf_net="collectri", pathway_net="progeny", organism="human",
                stat="stat", tmin=5, top=12,
                parts=None,              # {"samples": false} skips the per-sample activity (heatmap)
                sample_layer="vst",      # per-sample input: a normalised log-scale layer (vst, else log_cpm)
                condition="condition", heatmap_top=10)


def _safe(s):
    return str(s).replace(" ", "_").replace("/", "_")


def _sample_matrix(adata, layer):
    """Samples x genes of a normalised log-scale layer (decoupler's bulk tutorial scores ULM on such a matrix)."""
    for lay in (layer, "vst", "log_cpm"):
        if lay and lay in adata.layers:
            X = adata.layers[lay]
            X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
            return pd.DataFrame(X.astype(float), index=[str(o) for o in adata.obs_names],
                                columns=[str(g) for g in adata.var_names]), lay
    return None, None


def run(adata, project=None, **params):
    import decoupler as dc

    p = {**DEFAULTS, **params}
    parts = methods.parts_enabled(methods.get("tf_pathway_activity"), p.get("parts"))
    mat, used_layer = _sample_matrix(adata, p["sample_layer"]) if "samples" in parts else (None, None)
    ran = ["contrast"]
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
        if mat is not None:
            # per-sample activity: the same ULM on each sample's normalised profile (decoupler bulk tutorial)
            net = enrich.match_case(net0, mat.columns)
            if "weight" not in net:
                net["weight"] = 1.0
            es_s, _ = dc.mt.ulm(mat, net, tmin=p["tmin"])
            adata.uns[f"{kind}_samples"] = es_s
            if "samples" not in ran:
                ran.append("samples")
            if project is not None:
                es_s.rename_axis("sample").reset_index().to_csv(table_path(project, f"{kind}_per_sample"), index=False)
                first = next(iter(res.get(kind, {}).values()), None)
                terms = [x for x in (first["source"] if first is not None else es_s.columns) if x in es_s.columns]
                sc = es_s[terms[: int(p["heatmap_top"])]]
                ck = p["condition"]
                obs = adata.obs.assign(_s=[str(o) for o in adata.obs_names])
                order = (obs.sort_values(ck, kind="stable")["_s"] if ck in obs.columns else obs["_s"]).tolist()
                z = ((sc - sc.mean()) / sc.std(ddof=1).replace(0, np.nan)).T[order]   # row z-score for display
                save_plot_data(z.rename_axis("term").reset_index(), project, f"{kind}_samples_heatmap")
                if ck in obs.columns:
                    save_plot_data(pd.DataFrame({"sample": obs["_s"].values, "condition": obs[ck].astype(str).values}),
                                   project, "activity_samples")
    for kind, d in res.items():
        adata.uns[kind] = d[""] if list(d) == [""] else d
    adata.uns["tf_pathway_activity"] = {"parts": ran, "sample_layer": used_layer}
    return adata
