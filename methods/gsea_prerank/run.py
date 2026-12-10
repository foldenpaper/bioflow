"""Pre-ranked GSEA with the R package fgsea (via official.R) on the DE statistic of each contrast / group.

NES, p values (multilevel, eps = 0), BH padj and leading edges come from fgsea; the running-sum curves for
figures are redrawn in Python from the same ranking (enrich.running_enrichment), they are not statistics."""
from __future__ import annotations

import numpy as np
import pandas as pd

from bioflow import enrich, methods, rcall
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(de_key="bulk_de", gene_sets="hallmark", organism="human", stat="stat", tmin=10, tmax=500,
                top=10, seed=0, prefix="gsea", curves=True, max_curves=12, rank_bins=200,
                deduplicate_jaccard=None, n_cpus=None)


def _safe(s):
    return str(s).replace(" ", "_").replace("/", "_")


def _run_fgsea(v: pd.DataFrame, net: pd.DataFrame, *, tmin: int, tmax: int, seed: int,
               n_cpus: int | None = None) -> pd.DataFrame:
    stats = pd.DataFrame({"stat": v.iloc[0].to_numpy(dtype=float)}, index=v.columns.astype(str))
    stats = stats[np.isfinite(stats["stat"])]
    sets = net[net["target"].isin(set(stats.index))].groupby("source")["target"].apply(list).to_dict()
    res = rcall.call(methods.get("gsea_prerank"), {"stats": stats, "pathways": sets},
                     {"min_size": int(tmin), "max_size": int(tmax), "seed": int(seed),
                      # many sets are worth forking for; a handful is faster on one core
                      "n_cpus": methods.default_n_cpus(n_cpus, n_features=10 * len(sets))})
    return res["tables"]["gsea"]


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    prefix = str(p["prefix"] or "gsea")
    out = {}
    cached_groups = []
    net0 = enrich.to_net(p["gene_sets"], p["organism"])
    for group, de in enrich.de_tables(adata, p["de_key"]).items():
        v = enrich.stat_frame(de, p["stat"])
        net = enrich.match_case(net0, v.columns)[["source", "target"]]
        fg = _run_fgsea(v, net, tmin=p["tmin"], tmax=p["tmax"], seed=p["seed"], n_cpus=p["n_cpus"])
        t = pd.DataFrame({
            "set": fg["pathway"].astype(str).to_numpy(),
            "score": fg["NES"].to_numpy(dtype=float),
            "pvalue": fg["pval"].to_numpy(dtype=float),
            "padj": fg["padj"].to_numpy(dtype=float),
            "n_genes": fg["size"].astype(int).to_numpy(),
        })
        stats_s = pd.Series(v.iloc[0].to_numpy(dtype=float), index=v.columns.astype(str))
        by_source = net.groupby("source")["target"].apply(list).to_dict()
        re_cache = {}
        for s_name in t["set"]:
            re_cache[s_name] = enrich.running_enrichment(stats_s, by_source.get(s_name, []))
        t["es"] = fg["ES"].to_numpy(dtype=float)
        t["leading_edge"] = fg["leadingEdge"].fillna("").astype(str).to_numpy()
        t["n_leading_edge"] = [len([g for g in x.split(";") if g]) for x in t["leading_edge"]]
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
