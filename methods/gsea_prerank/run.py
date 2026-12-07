"""Pre-ranked GSEA (decoupler) on the DE statistic of each contrast / group."""
from __future__ import annotations

import pandas as pd

from bioflow import enrich
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(de_key="bulk_de", gene_sets="hallmark", organism="human", stat="stat", tmin=10,
                top=10, times=1000, seed=0, prefix="gsea", curves=True, max_curves=12, rank_bins=200,
                deduplicate_jaccard=None)


def _safe(s):
    return str(s).replace(" ", "_").replace("/", "_")


def _run_decoupler_gsea(dc, v: pd.DataFrame, net: pd.DataFrame, *, tmin: int, times: int, seed: int):
    """Run decoupler GSEA returning (es_df, raw_pvalue_df, bh_padj_df) without double-BH.

    In decoupler>=2.0, dc.mt.gsea() applies BH FDR internally to its second return value before
    returning. When running the real decoupler Method object, invoke its underlying permutation
    engine (dc.mt.gsea.func with dc.pp.extract/prune/idxmat) to keep exact raw empirical
    permutation p-values and apply BH exactly once. Falls back cleanly for test mocks.
    """
    gsea_fn = dc.mt.gsea
    if (
        hasattr(gsea_fn, "func")
        and hasattr(dc, "pp")
        and all(hasattr(dc.pp, k) for k in ("extract", "prune", "idxmat"))
    ):
        mat, obs, var = dc.pp.extract(v, empty=True, shuffle=True)
        pruned = dc.pp.prune(features=var, net=net, tmin=tmin)
        sources, cnct, starts, offsets = dc.pp.idxmat(features=var, net=pruned)
        es_arr, pv_arr = gsea_fn.func(mat, cnct, starts, offsets, times=times, seed=seed)
        es_df = pd.DataFrame(es_arr, index=obs, columns=sources)
        raw_p_df = pd.DataFrame(pv_arr, index=obs, columns=sources)
        padj_df = pd.DataFrame(
            [enrich.bh(raw_p_df.iloc[i].to_numpy(dtype=float)) for i in range(len(obs))],
            index=obs,
            columns=sources,
        )
        return es_df, raw_p_df, padj_df

    es, pv = gsea_fn(v, net, tmin=tmin, times=times, seed=seed)
    if isinstance(es, pd.Series):
        es = pd.DataFrame([es], index=v.index)
    if isinstance(pv, pd.Series):
        pv = pd.DataFrame([pv], index=v.index)
    padj = pd.DataFrame(
        [enrich.bh(pv.iloc[i].to_numpy(dtype=float)) for i in range(len(pv))],
        index=pv.index,
        columns=pv.columns,
    )
    return es, pv, padj


def run(adata, project=None, **params):
    import decoupler as dc

    p = {**DEFAULTS, **params}
    prefix = str(p["prefix"] or "gsea")
    out = {}
    cached_groups = []
    net0 = enrich.to_net(p["gene_sets"], p["organism"])
    for group, de in enrich.de_tables(adata, p["de_key"]).items():
        v = enrich.stat_frame(de, p["stat"])
        net = enrich.match_case(net0, v.columns)[["source", "target"]]
        es, raw_pv, padj_df = _run_decoupler_gsea(dc, v, net, tmin=p["tmin"], times=p["times"], seed=p["seed"])
        size = net[net["target"].isin(set(v.columns))].groupby("source").size()
        t = pd.DataFrame({
            "set": list(es.columns),
            "score": es.iloc[0].to_numpy(dtype=float),
            "pvalue": raw_pv.iloc[0].to_numpy(dtype=float),
            "padj": padj_df.iloc[0].to_numpy(dtype=float),
        })
        t["n_genes"] = t["set"].map(size).fillna(0).astype(int)
        stats_s = pd.Series(v.iloc[0].to_numpy(dtype=float), index=v.columns.astype(str))
        by_source = net.groupby("source")["target"].apply(list).to_dict()
        re_cache = {}
        raw_es, n_le, le_str = [], [], []
        for s_name in t["set"]:
            info = enrich.running_enrichment(stats_s, by_source.get(s_name, []))
            re_cache[s_name] = info
            raw_es.append(info["es"])
            n_le.append(len(info["leading_edge"]))
            le_str.append(";".join(info["leading_edge"]))
        t["es"] = raw_es
        t["n_leading_edge"] = n_le
        t["leading_edge"] = le_str
        t = t.assign(_a=-t["score"].abs()).sort_values(["padj", "pvalue", "_a"]).drop(columns="_a").reset_index(drop=True)
        if p.get("deduplicate_jaccard") is not None:
            le_sets = {
                s_name: (set(re_cache[s_name]["leading_edge"]) or set(by_source.get(s_name, [])))
                for s_name in t["set"]
            }
            t = enrich.deduplicate_sets_jaccard(t, le_sets, float(p["deduplicate_jaccard"]), set_col="set")
        out[group] = t
        cmp_name = str(group) if group else "contrast"
        cached_groups.append((cmp_name, stats_s, t, re_cache))
        if project is not None:
            suffix = f"_{_safe(group)}" if group else ""
            t.to_csv(table_path(project, f"{prefix}{suffix}"), index=False)
            top = t.head(p["top"]).rename(columns={"set": "term"})
            save_plot_data(top[["term", "score", "padj"]], project, f"{prefix}{suffix}")
    if project is not None and p["curves"] and cached_groups:
        all_stats = pd.concat([t.assign(_cmp=cmp_name) for cmp_name, _, t, _ in cached_groups], ignore_index=True)
        tested_union = list(dict.fromkeys(all_stats["set"].astype(str)))
        if tested_union:
            if isinstance(p["gene_sets"], dict):
                ordered = [str(s) for s in p["gene_sets"] if str(s) in set(tested_union)]
            else:
                ordered = tested_union
            max_c = int(p["max_curves"])
            if len(ordered) <= max_c:
                chosen_sets = ordered
            else:
                agg = (all_stats.assign(_a=all_stats["score"].abs())
                       .groupby("set", as_index=True)
                       .agg(min_padj=("padj", "min"), max_abs=("_a", "max"))
                       .sort_values(["min_padj", "max_abs"], ascending=[True, False]))
                chosen_sets = [s for s in agg.index if s in set(tested_union)][:max_c]
            stat_rows, curve_frames, tick_frames, rank_frames = [], [], [], []
            for cmp_name, stats_s, t, re_cache in cached_groups:
                t_idx = t.set_index("set")
                rp = enrich.rank_profile(stats_s, n_bins=int(p["rank_bins"]))
                rp.insert(0, "comparison", cmp_name)
                rank_frames.append(rp)
                for pw in chosen_sets:
                    if pw not in t_idx.index:
                        continue
                    row = t_idx.loc[pw]
                    info = re_cache[pw]
                    stat_rows.append({
                        "comparison": cmp_name,
                        "pathway": pw,
                        "nes": float(row["score"]),
                        "es": float(row["es"]),
                        "pvalue": float(row["pvalue"]),
                        "padj": float(row["padj"]),
                        "n_genes": int(row["n_genes"]),
                        "n_leading_edge": int(row["n_leading_edge"]),
                    })
                    cf = info["curve"].copy()
                    cf.insert(0, "pathway", pw)
                    cf.insert(0, "comparison", cmp_name)
                    curve_frames.append(cf)
                    tf = pd.DataFrame({"comparison": cmp_name, "pathway": pw, "rank": info["ticks"]})
                    tick_frames.append(tf)
            save_plot_data(pd.DataFrame(stat_rows), project, f"{prefix}_stats")
            save_plot_data(pd.concat(curve_frames, ignore_index=True) if curve_frames
                           else pd.DataFrame(columns=["comparison", "pathway", "rank", "es"]),
                           project, f"{prefix}_curves")
            save_plot_data(pd.concat(tick_frames, ignore_index=True) if tick_frames
                           else pd.DataFrame(columns=["comparison", "pathway", "rank"]),
                           project, f"{prefix}_ticks")
            save_plot_data(pd.concat(rank_frames, ignore_index=True), project, f"{prefix}_ranks")
    res_val = out if len(out) > 1 or "" not in out else out[""]
    adata.uns["gsea"] = res_val
    if prefix != "gsea":
        adata.uns[prefix] = res_val
    return adata
