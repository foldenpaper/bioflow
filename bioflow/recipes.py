"""Generic analysis recipes that `bioflow run` executes from plan.yaml.

Generalized from notebooks/02_ir_liver_gse315482.py (the worked real-data example).

- sc_condition: download -> QC (MAD) -> doublets -> normalize/HVG/PCA -> [Harmony] ->
  Leiden + marker annotation -> composition -> pseudobulk DESeq2 per cell type -> figure.
- spatial_condition: download -> QC -> normalize -> marker-named expression clusters ->
  squidpy statistics per section -> [gradient tertiles, e.g. liver zonation] ->
  pseudobulk DESeq2 per cluster or tertile -> [signature from an sc dataset] -> figure.

Each recipe returns a summary dict (also written to results/summary/<id>.json), which the
report draft reads, so numbers in the report always come from the run.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

from . import io, methods, notebook as nb
from .figures import layout, save_figure, save_plot_data
from .project import output_group


def _safe(name: str) -> str:
    return str(name).replace(" ", "_").replace("/", "_")


def _step(project, ds, num, status, method="", note=""):
    nb.set_step(project, ds, num, status, method=method, note=note)


def _tables(project, ds) -> Path:
    t = Path(project) / "results" / "tables" / ds
    t.mkdir(parents=True, exist_ok=True)
    return t


def load_dataset(project, d: dict, data_dir: Path, quick: bool = False, seed: int = 0):
    """Download each sample's files and read them into one AnnData."""
    import scanpy as sc

    ds = d["id"]
    _step(project, ds, "00", "running", "bioflow.io")
    parts = []
    for s in d["samples"]:
        files = [io.download(u, data_dir / d["gse"]) for u in s["files"]]
        obs = {"gsm": s["gsm"]}
        if s.get("batch"):
            obs["batch"] = s["batch"]
        parts.append(io.read_sample(s["reader"], files, s["sample"], s["condition"], obs))
    adata = io.concat(parts)
    if quick:
        sc.pp.subsample(adata, n_obs=min(6000, adata.n_obs), random_state=seed)
    adata.uns["dataset"] = ds
    counts = adata.obs["sample"].value_counts().reindex([s["sample"] for s in d["samples"]])
    unit = "spots" if d["modality"] == "spatial" else "cells"
    _step(project, ds, "00", "done", "bioflow.io", f"{adata.n_obs:,} {unit} × {adata.n_vars:,} genes; "
          + ", ".join(f"{k} {v:,}" for k, v in counts.items()))
    nb.upsert_dataset(project, ds, status="downloaded")
    return adata


def _de_counts(de: dict, padj=0.05, lfc=1.0) -> dict:
    return {ct: {"up": int(((d.padj < padj) & (d.log2FoldChange > lfc)).sum()),
                 "down": int(((d.padj < padj) & (d.log2FoldChange < -lfc)).sum()),
                 "tested": int(d.padj.notna().sum())} for ct, d in de.items()}


def sc_condition(project, d: dict, ctx: dict) -> dict:
    ds, p, c = d["id"], d["params"], d["contrast"]
    seed = ctx.get("seed", 0)
    adata = load_dataset(project, d, ctx["data_dir"], ctx.get("quick", False), seed)
    adata = methods.run("qc_mad_filtering", adata, project, dataset=ds, **(p.get("qc") or {}))
    if p.get("doublets", True):
        try:
            adata = methods.run("doublet_scrublet", adata, project, dataset=ds)
        except Exception as e:  # noqa: BLE001  contract card: record and go on
            _step(project, ds, "01", "failed", "doublet_scrublet", f"skipped: {e}")
    adata = methods.run("normalize_hvg_pca", adata, project, dataset=ds, seed=seed, **(p.get("normalize") or {}))
    ann = dict(p.get("annotation") or {})
    if p.get("integrate") == "harmony":
        adata = methods.run("harmony_integration", adata, project, dataset=ds, batch_key="batch", seed=seed)
        ann.setdefault("use_rep", "X_pca_harmony")
    else:
        _step(project, ds, "02", "skip", "", "one batch, no integration")
    adata = methods.run("leiden_marker_annotation", adata, project, dataset=ds, seed=seed, **ann)

    with output_group(ds):
        comp = (adata.obs.groupby(["sample", "condition", "cell_type"], observed=True).size()
                .rename("n_cells").reset_index())
        comp["fraction"] = comp["n_cells"] / comp.groupby("sample")["n_cells"].transform("sum")
        comp.to_csv(_tables(project, ds) / "composition.csv", index=False)

    if p.get("de") is not None:
        de_p = {"exclude": ["Unassigned"], **(p.get("de") or {})}
        de_p["exclude"] = tuple(de_p["exclude"])
        adata = methods.run("pseudobulk_deseq2", adata, project, dataset=ds, treated=c["treated"],
                            reference=c["reference"], condition_key=c.get("key", "condition"), **de_p)
    else:
        _step(project, ds, "04", "skip", "", "fewer than 2 replicates per group: descriptive only")
    de = adata.uns.get("pseudobulk_de", {})
    counts = _de_counts(de)
    order = sorted(counts, key=lambda k: counts[k]["up"] + counts[k]["down"], reverse=True)
    reps = adata.obs.groupby("condition", observed=True)["sample"].nunique().to_dict()
    frac = (comp.groupby(["condition", "cell_type"], observed=True)["fraction"].mean()
            .unstack(0).round(4))
    summary = {"id": ds, "modality": d["modality"], "n_cells": int(adata.n_obs),
               "n_genes": int(adata.n_vars), "replicates": reps,
               "cell_types": adata.obs["cell_type"].value_counts().to_dict(),
               "mean_fraction": frac.to_dict(), "de": counts, "de_order": order,
               "contrast": c, "excluded": d.get("excluded", [])}
    ctx.setdefault("adata", {})[ds] = adata
    ctx.setdefault("de", {})[ds] = de
    ctx.setdefault("contrast", {})[ds] = c
    sc_figure(project, d, summary)
    return summary


def sc_figure(project, d: dict, summary: dict, name: str | None = None) -> Path:
    from . import plots

    ds, c = d["id"], d["contrast"]
    _step(project, ds, "09", "running", "bioflow.plots")
    P = f"{ds}/"
    order = summary["de_order"]
    fig, ax = layout("ADB;C;EFG", width="double", height_mm=215, height_ratios=[1.1, 1, 1.1],
                     width_ratios=[[1.1, 1, 1.15], None, [1, 1, 0.9]])
    plots.embedding(project, P + "umap", color="cell_type", ax=ax["A"], legend="on_data")
    plots.composition(project, P + "umap", ax=ax["B"])
    plots.dotplot(project, P + "marker_dotplot", ax=ax["C"])
    plots.embedding(project, P + "umap", color="condition", ax=ax["D"], legend="right")
    for k, ct in zip("EF", order[:2]):
        plots.volcano(project, P + f"volcano_{_safe(ct)}", ax=ax[k],
                      title=f"{ct}\n{c['treated']} vs {c['reference']}", label_top=8)
    for k in "EF"[len(order[:2]):]:
        ax[k].set_axis_off()
    if order:
        t = pd.read_csv(_tables(project, ds) / f"de_{_safe(order[0])}.csv").dropna(subset=["padj"])
        plots.sample_expression(project, P + f"pseudobulk_{_safe(order[0])}",
                                genes=list(t.nsmallest(6, "padj")["gene"]), ax=ax["G"])
        ax["G"].tick_params(axis="x", labelrotation=90)
    else:
        ax["G"].set_axis_off()
    out = Path(project) / "results" / "figures" / (name or f"Figure_{ds}")
    save_figure(fig, out)
    n = summary["replicates"]
    reps = ", ".join(f"{k} n = {v}" for k, v in n.items())
    cap = (f"a, UMAP of {summary['n_cells']:,} cells after QC, coloured by cell type (Leiden clusters "
           f"named by marker scores). b, cell-type fractions per sample. c, marker genes per cell type "
           f"(dot size: fraction expressing; colour: mean scaled expression). d, UMAP by condition. "
           f"e–f, pseudobulk DESeq2 ({c['treated']} vs {c['reference']}, samples as replicates; {reps}) "
           f"in the two cell types with most DE genes (padj < 0.05, |log2FC| > 1). "
           f"g, top DE genes of the first, log CPM per sample.")
    if min(n.values(), default=0) < 3:
        cap += " With fewer than three replicates per group the DE results are exploratory."
    out.with_suffix(".caption.md").write_text(cap + "\n", encoding="utf-8")
    _step(project, ds, "09", "done", "bioflow.plots", out.name)
    return out


def _gradient_tertiles(st, g: dict, markers: dict, seed: int):
    import scanpy as sc

    upper = {v.upper(): v for v in st.var_names}
    for zname in (g["high"], g["low"], g.get("readout")):
        if not zname:
            continue
        genes = [upper[x.upper()] for x in markers[zname] if x.upper() in upper]
        sc.tl.score_genes(st, genes, score_name=f"score_{zname}", random_state=seed)
    st.obs[g.get("name", "gradient")] = st.obs[f"score_{g['high']}"] - st.obs[f"score_{g['low']}"]
    labels = {0: g["low"], 1: "Mid", 2: g["high"]}
    st.obs["zone"] = (st.obs.groupby("sample", observed=True)[g.get("name", "gradient")]
                      .transform(lambda v: pd.qcut(v.rank(method="first"), 3, labels=False))
                      .map(labels).astype("category"))
    return st


def spatial_condition(project, d: dict, ctx: dict) -> dict:
    import scanpy as sc

    ds, p, c = d["id"], d["params"], d["contrast"]
    seed = ctx.get("seed", 0)
    st = load_dataset(project, d, ctx["data_dir"], False, seed)
    st = methods.run("qc_mad_filtering", st, project, dataset=ds, **(p.get("qc") or {}))
    st = methods.run("normalize_hvg_pca", st, project, dataset=ds, seed=seed, **(p.get("normalize") or {}))
    dom = dict(p.get("domains") or {})
    markers = dom.get("markers")
    st = methods.run("leiden_marker_annotation", st, project, dataset=ds, key="domain", seed=seed, **dom)
    n_perms = (p.get("stats") or {}).get("n_perms", 100)
    st = methods.run("squidpy_spatial_stats", st, project, dataset=ds, cluster_key="domain",
                     library_key="library_id", n_perms=20 if ctx.get("quick") else n_perms, seed=seed)
    cross = pd.crosstab(st.obs["domain"], st.obs["condition"], normalize="columns")
    confounded = bool((cross.max(axis=1) > 0.2).sum() and
                      ((cross.T / cross.sum(axis=1)).max() > 0.85).mean() > 0.5)
    summary = {"id": ds, "modality": "spatial", "n_spots": int(st.n_obs),
               "sections": st.obs.groupby("condition", observed=True)["sample"].nunique().to_dict(),
               "domains": st.obs["domain"].value_counts().to_dict(),
               "clusters_follow_condition": confounded, "contrast": c}
    group_key = "domain"
    g = p.get("gradient")
    if g and isinstance(markers, dict):
        _step(project, ds, "06", "running", "gradient tertiles")
        st = _gradient_tertiles(st, g, markers, seed)
        group_key = "zone"
        with output_group(ds):
            xy = pd.DataFrame(st.obsm["spatial"], columns=["x", "y"], index=st.obs_names)
            xy[["zone", "sample", "condition"]] = st.obs[["zone", "sample", "condition"]].values
            save_plot_data(xy, project, "spatial_zones")
            if g.get("readout"):
                zt = (st.obs.groupby(["sample", "condition", "zone"], observed=True)[f"score_{g['readout']}"]
                      .mean().rename("score").reset_index())
                zt["zone"] = pd.Categorical(zt["zone"], [g["high"], "Mid", g["low"]])
                zt = zt.sort_values(["zone", "sample"])
                zt.to_csv(_tables(project, ds) / "readout_by_zone.csv", index=False)
                save_plot_data(zt.rename(columns={"score": "log_cpm"}).assign(gene=zt["zone"].astype(str)),
                               project, "readout_by_zone")
                summary["readout_by_zone"] = (zt.groupby(["zone", "condition"], observed=True)["score"]
                                              .mean().round(4).unstack().to_dict())
        _step(project, ds, "06", "done", "gradient tertiles",
              f"zone = per-section tertile of {g['high']} − {g['low']} score")
    if p.get("de") is not None:
        st = methods.run("pseudobulk_deseq2", st, project, dataset=ds, group_key=group_key,
                         treated=c["treated"], reference=c["reference"],
                         condition_key=c.get("key", "condition"), exclude=("Unassigned",),
                         **dict(p.get("de") or {}))
    else:
        _step(project, ds, "04", "skip", "", "fewer than 2 sections per group: descriptive only")
    de = st.uns.get("pseudobulk_de", {})
    summary["de_group"] = group_key
    summary["de"] = _de_counts(de)
    summary["de_order"] = sorted(summary["de"], key=lambda k: sum(summary["de"][k][x] for x in ("up", "down")),
                                 reverse=True)
    src = p.get("signature_from")
    if src and src in ctx.get("de", {}):
        sde = ctx["de"][src]
        cnt = _de_counts(sde)
        if cnt:
            best = max(cnt, key=lambda k: cnt[k]["up"])
            t = sde[best].dropna(subset=["padj"])
            up = [x for x in t[(t.padj < 0.05) & (t.log2FoldChange > 1)].nsmallest(50, "padj")["gene"]
                  if x in st.var_names]
            if len(up) >= 5:
                sc.tl.score_genes(st, up, score_name="signature", random_state=seed)
                per = st.obs.groupby(["sample", "condition"], observed=True)["signature"].mean()
                per = per.rename("mean_score").reset_index().assign(
                    signature=f"{src} {best} up (n={len(up)})")
                per.to_csv(_tables(project, ds) / "signature_by_section.csv", index=False)
                with output_group(ds):
                    xy = pd.DataFrame(st.obsm["spatial"], columns=["x", "y"], index=st.obs_names)
                    xy["score"] = st.obs["signature"].values
                    xy["sample"] = st.obs["sample"].values
                    save_plot_data(xy, project, "signature_spatial")
                summary["signature"] = {"from": src, "cell_type": best, "n_genes": len(up),
                                        "treated": ctx.get("contrast", {}).get(src, c)["treated"],
                                        "by_condition": per.groupby("condition")["mean_score"].mean()
                                        .round(4).to_dict()}
    ctx.setdefault("adata", {})[ds] = st
    spatial_figure(project, d, summary)
    return summary


def spatial_figure(project, d: dict, summary: dict, name: str | None = None) -> Path:
    from . import plots

    ds, c, g = d["id"], d["contrast"], d["params"].get("gradient")
    _step(project, ds, "09", "running", "bioflow.plots")
    Q = f"{ds}/"
    by = {}
    for s in d["samples"]:
        by.setdefault(s["condition"], []).append(s["sample"])
    sections = (by.get(c["reference"], [])[:2] + by.get(c["treated"], [])[:2])[:4]
    top = "ABCD"[:len(sections)]
    rows = [top]
    if g:
        rows.append("EFGH"[:len(sections)])
    half = max(1, len(sections) // 2)
    rows.append("I" * half + "J" * (len(sections) - half) if len(sections) > 1 else "IJ")
    fig, ax = layout(";".join(rows), width="double", height_mm=65 * len(rows),
                     height_ratios=[1] * (len(rows) - 1) + [1.1])
    for k, smp in zip(top, sections):
        plots.spatial(project, Q + "spatial_clusters", color="domain", ax=ax[k],
                      title=f"{smp}\nexpression clusters", where={"sample": smp}, legend=(k == top[-1]))
    if g:
        for k, smp in zip("EFGH", sections):
            plots.spatial(project, Q + "spatial_zones", color="zone", ax=ax[k], title=f"{smp}\n{g.get('name', 'gradient')} tertiles",
                          where={"sample": smp}, legend=(k == "EFGH"[len(sections) - 1]), palette_key="domain")
        if g.get("readout"):
            plots.sample_expression(project, Q + "readout_by_zone", ax=ax["I"],
                                    ylabel=f"{g['readout']} score", italic=False)
        else:
            ax["I"].set_axis_off()
    else:
        plots.composition(project, Q + "spatial_clusters", color="domain", ax=ax["I"])
    if summary["de_order"]:
        z = summary["de_order"][0]
        plots.volcano(project, Q + f"volcano_{_safe(z)}", ax=ax["J"],
                      title=f"{z}, {c['treated']} vs {c['reference']}", label_top=8)
    elif summary.get("signature"):
        sg = summary["signature"]
        smp = by.get(c["treated"], sections)[0]
        plots.spatial(project, Q + "signature_spatial", color="score", ax=ax["J"], where={"sample": smp},
                      title=f"{smp}\n{sg['cell_type']} {sg.get('treated', c['treated'])}-up signature", legend="score")
    else:
        ax["J"].set_axis_off()
    out = Path(project) / "results" / "figures" / (name or f"Figure_{ds}")
    save_figure(fig, out)
    n = summary["sections"]
    abc = "abcdefghij"
    k = len(sections)
    rng = lambda a, b: abc[a] if a == b else f"{abc[a]}–{abc[b]}"  # noqa: E731
    cap = f"{rng(0, k - 1)}, Leiden expression clusters per section, named by marker scores."
    if summary.get("clusters_follow_condition"):
        cap += (" On these sections the clusters follow the condition, so they show the global "
                f"{c['treated']} vs {c['reference']} difference rather than anatomical domains.")
    i = k
    if g:
        cap += f" {rng(k, 2 * k - 1)}, per-section tertiles of {g['high']} − {g['low']} score."
        i = 2 * k
        if g.get("readout"):
            cap += f" {abc[i]}, mean {g['readout']} score per tertile, one dot per section."
    else:
        cap += f" {abc[i]}, cluster fractions per section."
    if summary["de_order"]:
        cap += (f" {abc[i + 1]}, pseudobulk DESeq2 within the {summary['de_group']} with most DE genes, "
                f"sections as replicates ({', '.join(f'{k} n = {v}' for k, v in n.items())}).")
    elif summary.get("signature"):
        sg = summary["signature"]
        cap += (f" {abc[i + 1]}, score of the {sg['n_genes']} genes up in {sg.get('treated', c['treated'])} {sg['cell_type']} "
                f"({sg['from']}) on a {c['treated']} section.")
    if min(n.values(), default=0) < 3:
        cap += " Fewer than three sections per group: exploratory."
    out.with_suffix(".caption.md").write_text(cap + "\n", encoding="utf-8")
    _step(project, ds, "09", "done", "bioflow.plots", out.name)
    return out


RECIPES = {"sc_condition": sc_condition, "spatial_condition": spatial_condition}


def run_plan(project, plan: dict, data_dir=None, only=None, quick=False, force=False) -> dict:
    """Execute every dataset block of an approved plan; sc blocks first (spatial may use them)."""
    from .plan import check
    from .project import write_manifest

    problems = [x for x in check(plan) if not (force and "approved" in x)]
    if problems:
        raise ValueError("plan not runnable:\n- " + "\n- ".join(problems))
    project = Path(project)
    nb.init_notebook(project)
    data_dir = Path(data_dir or (Path("/content/data") if Path("/content").exists()
                                 else Path.home() / "bioflow_data"))
    ctx = {"seed": plan.get("seed", 0), "data_dir": data_dir, "quick": quick}
    t0 = time.time()
    out = {}
    blocks = sorted(plan["datasets"], key=lambda d: d["recipe"] != "sc_condition")
    for d in blocks:
        if only and d["id"] not in only:
            continue
        nb.upsert_dataset(project, d["id"], title=d.get("title", ""), modality=d["modality"],
                          organism=d.get("organism", ""), samples=len(d["samples"]), source="GEO",
                          url=f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={d['gse']}",
                          design=f"{d['contrast']['treated']} vs {d['contrast']['reference']}")
        np.random.seed(ctx["seed"])
        out[d["id"]] = RECIPES[d["recipe"]](project, d, ctx)
        nb.upsert_dataset(project, d["id"], status="analyzing")
        sdir = project / "results" / "summary"
        sdir.mkdir(parents=True, exist_ok=True)
        (sdir / f"{d['id']}.json").write_text(json.dumps(out[d["id"]], indent=2, default=str,
                                                         ensure_ascii=False), encoding="utf-8")
    write_manifest(project, seed=ctx["seed"], extra={"datasets": list(out), "quick": quick,
                                                     "runtime_min": round((time.time() - t0) / 60, 1)})
    nb.log(project, f"bioflow run: {', '.join(out)} in {(time.time() - t0) / 60:.1f} min")
    return out
