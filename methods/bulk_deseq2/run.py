"""DESeq2 Wald test, treated vs reference, optional covariates (e.g. batch) in the design.

backend="auto" (default) runs the authors' R package through official.R (user decision 2026-12-10, after
bioflow verify-official showed PyDESeq2 0.7 differs from R DESeq2 at <= 3 residual df); without R and DESeq2 it
falls back to PyDESeq2 and says so in uns['deseq2_backend'] and the table's attrs. backend="r" | "python" forces one."""
from __future__ import annotations

import numpy as np
import pandas as pd

from bioflow.figures import save_plot_data
from bioflow.methods import default_n_cpus, require_contrast
from bioflow.project import table_path

DEFAULTS = dict(sample_key="sample", condition_key="condition", treated=None, reference=None,
                covariates=(), alpha=0.05, top_genes=8, exclude_samples=(), n_cpus=None, shrink_lfc=True,
                backend="auto", parts=None, hidden_batch_method="svaseq", n_factors=2, lrt_reduced=None, seed=0)
R_ONLY_PARTS = ("lrt", "hidden_batch", "ihw")  # small cards that only the R backend runs


def write_outputs(adata, res, project, p, name="de"):
    """Shared by the bulk DE cards: table, volcano data, top genes per sample."""
    adata.uns["bulk_de"] = res
    if project is None:
        return
    res.to_csv(table_path(project, name), index=False)
    save_plot_data(res[["gene", "log2FoldChange", "padj"]].dropna(), project, "volcano")
    sig = res.dropna(subset=["padj"]).sort_values("padj")
    top = list(sig["gene"].head(p["top_genes"]))
    lc = pd.DataFrame(adata.layers["log_cpm"] if "log_cpm" in adata.layers else
                      np.log2(adata.layers["counts"] / adata.layers["counts"].sum(1, keepdims=True) * 1e6 + 1),
                      index=adata.obs_names, columns=adata.var_names)[top]
    long = lc.assign(sample=adata.obs[p["sample_key"]].astype(str).values,
                     condition=adata.obs[p["condition_key"]].astype(str).values)
    save_plot_data(long.melt(id_vars=["sample", "condition"], var_name="gene", value_name="log_cpm"),
                   project, "top_genes")
    # DE figure data (bioflow.recipes_bulk.bulk_de_figure): every tested gene, and the top genes per sample
    cols = [c for c in ("gene", "baseMean", "AveExpr", "log2FoldChange", "log2FC_shrunk", "pvalue", "padj")
            if c in res.columns]
    save_plot_data(res[cols], project, "de_full")
    top_n = list(sig["gene"].head(p.get("heatmap_genes", 30)))
    if len(top_n) >= 2:
        lc_all = pd.DataFrame(adata.layers["log_cpm"] if "log_cpm" in adata.layers else
                              np.log2(adata.layers["counts"] / adata.layers["counts"].sum(1, keepdims=True) * 1e6 + 1),
                              index=adata.obs[p["sample_key"]].astype(str).values, columns=adata.var_names)[top_n]
        order = adata.obs.assign(_s=adata.obs[p["sample_key"]].astype(str).values).sort_values(
            p["condition_key"], kind="stable")["_s"].tolist()
        z = ((lc_all - lc_all.mean()) / lc_all.std(ddof=1).replace(0, np.nan)).T[order]  # genes x samples, row z-score
        save_plot_data(z.rename_axis("gene").reset_index(), project, "de_heatmap")
        save_plot_data(pd.DataFrame({"sample": adata.obs[p["sample_key"]].astype(str).values,
                                     "condition": adata.obs[p["condition_key"]].astype(str).values}),
                       project, "de_samples")


def subset(adata, p):
    keep = ~adata.obs[p["sample_key"]].astype(str).isin(set(map(str, p["exclude_samples"] or ())))
    keep &= adata.obs[p["condition_key"]].astype(str).isin([p["treated"], p["reference"]])
    return adata[keep.values].copy()


def choose_backend(requested: str = "auto") -> str:
    """'r' when Rscript and DESeq2 are installed (or asked for), else 'python' (PyDESeq2)."""
    from bioflow import rcall
    if requested in ("r", "python"):
        return requested
    if requested != "auto":
        raise ValueError(f"backend must be auto, r or python (got {requested!r})")
    return "python" if rcall.missing(["DESeq2"]) else "r"


def _run_r(sub, p):
    from bioflow import methods, rcall
    from bioflow.omics import sample_design
    typed_meta, _, design, _dropped = sample_design(
        sub.obs, p["sample_key"], p["condition_key"], p["treated"], p["reference"], p["covariates"])
    meta = typed_meta.loc[sub.obs[p["sample_key"]].astype(str).values].copy()
    covs = [c for c in (p["covariates"] or ()) if c in meta.columns and c not in _dropped]
    factors = [c for c in covs if not pd.api.types.is_float_dtype(meta[c])]  # sample_design's continuous ones stay numeric
    samples = pd.DataFrame({c: (meta[c].astype(str) if c in factors else meta[c]).values for c in covs},
                           index=sub.obs_names.astype(str))
    samples["condition"] = meta[p["condition_key"]].astype(str).values
    counts = np.asarray(sub.layers["counts"]).round()
    on = p.get("_parts_on") or set()
    if "hidden_batch" in on and p["hidden_batch_method"] not in ("svaseq", "ruvg"):
        raise ValueError("hidden_batch_method must be svaseq or ruvg")
    inputs = {"counts": rcall.matrix(counts.T, sub.var_names.astype(str), samples.index, dense=True),
              "samples": samples}
    levels = []
    if "lrt" in on:  # all samples and all condition levels (the omnibus test), same covariates
        full = p["_full"]
        tm_all = full.obs.set_index(p["sample_key"], drop=False)
        sa = pd.DataFrame({c: (tm_all[c].astype(str) if c in factors else tm_all[c]).values for c in covs},
                          index=full.obs_names.astype(str))
        sa["condition"] = full.obs[p["condition_key"]].astype(str).values
        levels = sorted(set(sa["condition"]) - {str(p["reference"])})
        if len(levels) < 2:
            raise ValueError("bulk_deseq2 part lrt needs 3 or more condition levels (a 2-group LRT equals the Wald test)")
        inputs["counts_all"] = rcall.matrix(np.asarray(full.layers["counts"]).round().T, full.var_names.astype(str),
                                            sa.index, dense=True)
        inputs["samples_all"] = sa
    reduced = [c for c in (p["lrt_reduced"] if p["lrt_reduced"] is not None else covs)]
    res = rcall.call(methods.get("bulk_deseq2"), inputs,
                     {"treated": str(p["treated"]), "reference": str(p["reference"]), "covariates": covs, "factors": factors,
                      "alpha": float(p["alpha"]), "shrink_lfc": bool(p.get("shrink_lfc", True)),
                      "n_cpus": default_n_cpus(p["n_cpus"], n_features=counts.shape[1]),
                      "hidden_batch": p["hidden_batch_method"] if "hidden_batch" in on else "",
                      "n_factors": int(p["n_factors"]), "ihw": "ihw" in on, "seed": int(p["seed"]),
                      "lrt": "lrt" in on, "levels": levels, "lrt_reduced": reduced})
    t = res["tables"]["res"].reindex(sub.var_names.astype(str))
    out = t.rename_axis("gene").reset_index()
    out.attrs["backend"] = f"DESeq2 {res['versions'].get('DESeq2', '?')} (R {res['R']})"
    shrink = res["values"].get("shrink_type") or ""
    if shrink:
        out.attrs["lfc_shrink"] = shrink
    extra = {"parts": sorted(on), "design_r": res["values"].get("design"), "versions": res["versions"],
             "dispersion": res["tables"].get("dispersion")}
    if "hidden_factors" in res["tables"]:
        extra["hidden_factors"] = res["tables"]["hidden_factors"]
        extra["hidden_batch"] = res["values"].get("hidden_batch")
        extra["methods"] = [extra["hidden_batch"]]  # verify.yaml: deseq2.methods~svaseq | ~ruvg
        design = res["values"].get("design") or design
    if res["values"].get("ihw"):
        out.attrs["padj"] = "IHW (Ignatiadis et al. 2016) weighted BH; padj_bh holds plain BH"
    if "lrt" in res["tables"]:
        lrt = res["tables"]["lrt"].rename_axis("gene").reset_index()
        lrt.attrs["design"] = f"LRT full {res['values'].get('design')} vs reduced ~ {' + '.join(reduced) or '1'}"
        extra["lrt"] = lrt
    p["_extra"] = extra
    return out, design


def run(adata, project=None, **params):
    import warnings
    p = {**DEFAULTS, **params}
    p["treated"], p["reference"] = require_contrast(adata, p["condition_key"], p["treated"], p["reference"])
    sub = subset(adata, p)
    if p["exclude_samples"]:
        require_contrast(sub, p["condition_key"], p["treated"], p["reference"])
    backend = choose_backend(p["backend"])
    from bioflow import methods, rcall
    card = methods.get("bulk_deseq2")
    on = set(methods.parts_enabled(card, p["parts"]))
    p["_parts_on"] = on
    want = on & set(R_ONLY_PARTS)
    if want and backend != "r":
        raise ValueError(f"bulk_deseq2 parts {', '.join(sorted(want))} run only in R DESeq2 (backend r)")
    for part in methods.parts(card):  # packages a switched-on part needs beyond the card's own
        miss = rcall.missing(part["r_packages"]) if part["id"] in on and part["r_packages"] else []
        if miss:
            raise rcall.RPackageMissing(f"bulk_deseq2 part {part['id']} needs R packages {', '.join(miss)}")
    keep_all = ~adata.obs[p["sample_key"]].astype(str).isin(set(map(str, p["exclude_samples"] or ())))
    p["_full"] = adata[keep_all.values].copy() if "lrt" in on else None
    if backend == "r":
        res, design = _run_r(sub, p)
        return _finish(adata, sub, res, design, project, p, backend)
    if p["backend"] == "auto":
        warnings.warn("bulk_deseq2: R DESeq2 not installed, falling back to PyDESeq2 (differs from R DESeq2 at "
                      "<= 3 residual df)", stacklevel=2)
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.default_inference import DefaultInference
    from pydeseq2.ds import DeseqStats

    counts = pd.DataFrame(np.asarray(sub.layers["counts"]).round().astype(int), index=sub.obs_names,
                          columns=sub.var_names)
    from bioflow.omics import sample_design

    typed_meta, _, design, _dropped = sample_design(
        sub.obs, p["sample_key"], p["condition_key"], p["treated"], p["reference"], p["covariates"]
    )
    meta = typed_meta.loc[sub.obs[p["sample_key"]].astype(str).values].copy()
    meta.index = sub.obs_names
    meta[p["condition_key"]] = pd.Categorical(
        meta[p["condition_key"]].astype(str), categories=[str(p["reference"]), str(p["treated"])]
    )
    workers = default_n_cpus(p["n_cpus"], n_features=counts.shape[1])
    dds = DeseqDataSet(counts=counts, metadata=meta, design=design, refit_cooks=True,
                       inference=DefaultInference(n_cpus=workers), quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=[p["condition_key"], p["treated"], p["reference"]], alpha=p["alpha"],
                    quiet=True)
    st.summary()
    raw_df = st.results_df.copy()
    res = raw_df.rename_axis("gene").reset_index()
    if p.get("shrink_lfc", True):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                st.lfc_shrink()
            res["log2FC_shrunk"] = st.results_df["log2FoldChange"].reindex(raw_df.index).to_numpy()
            res["lfcSE_shrunk"] = st.results_df["lfcSE"].reindex(raw_df.index).to_numpy()
        except Exception:
            pass
    res.attrs["backend"] = f"PyDESeq2 {_version('pydeseq2')}"
    return _finish(adata, sub, res, design, project, p, backend)


def _version(pkg):
    from importlib import metadata
    try:
        return metadata.version(pkg)
    except Exception:  # noqa: BLE001
        return "?"


def _finish(adata, sub, res, design, project, p, backend):
    reps = sub.obs[p["condition_key"]].astype(str).value_counts()
    res["n_samples_treated"] = int(reps.get(p["treated"], 0))
    res["n_samples_reference"] = int(reps.get(p["reference"], 0))
    res.attrs["design"] = design
    sub.uns["design"] = design
    write_outputs(sub, res, project, p)
    adata.uns["bulk_de"] = res
    adata.uns["de_design"] = design
    adata.uns["deseq2_backend"] = backend
    extra = p.get("_extra") or {"parts": sorted(p.get("_parts_on") or ())}
    adata.uns["deseq2"] = {k: v for k, v in extra.items() if k not in ("lrt", "dispersion", "hidden_factors")}
    if project is not None and extra.get("dispersion") is not None:  # plotDispEsts data for the DE figure
        save_plot_data(extra["dispersion"].rename_axis("gene").reset_index().dropna(), project, "dispersion")
    if extra.get("hidden_factors") is not None:
        hf = extra["hidden_factors"].rename_axis("sample").reset_index()
        adata.uns["deseq2_hidden_factors"] = hf
        if project is not None:
            hf.to_csv(table_path(project, "de_hidden_factors"), index=False)
    if extra.get("lrt") is not None:
        adata.uns["bulk_de_lrt"] = extra["lrt"]
        if project is not None:
            extra["lrt"].to_csv(table_path(project, "de_lrt"), index=False)
    return adata
