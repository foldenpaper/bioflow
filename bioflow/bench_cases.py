"""Benchmark cases for method cards (see bioflow.bench).

Each case is `fn(params, workdir, cache) -> {metric: value}`: it builds data with a known answer,
runs the card through `methods.run` exactly as a recipe would (plan defaults, see bioflow.plan),
and measures how close the result is to the truth. Pass rules live in card.yaml, not here, so
the thresholds are visible next to the card and can only change in a reviewed commit.

`cache` is shared by the cases of one `bench.run` call, so the toy sc object is filtered,
normalized and annotated once.
"""
from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from . import toydata

REGISTRY: dict[str, dict] = {}
SC = ("scanpy", "decoupler", "pydeseq2")
QC_PLAN = {"nmads": 5, "max_pct_mt": "auto"}  # bioflow.plan SC_DEFAULTS["qc"]


def case(name: str, packages=SC):
    def deco(fn):
        REGISTRY[name] = {"fn": fn, "packages": tuple(packages), "doc": (fn.__doc__ or "").strip()}
        return fn
    return deco


def _run(card, adata, workdir, **params):
    from . import methods
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return methods.run(card, adata, _project(workdir), **params)


def _project(workdir) -> Path:
    from .project import init_project
    return init_project("bench", workdir)  # idempotent: one scratch project per bench run


def _de_share(table: pd.DataFrame, genes, alpha=0.05) -> float:
    t = table.set_index("gene")
    g = [x for x in genes if x in t.index]
    return float((t.loc[g, "padj"] < alpha).mean()) if g else 0.0


def _background_fp(table: pd.DataFrame, exclude, alpha=0.05) -> float:
    t = table.set_index("gene").drop(list(exclude), errors="ignore")
    t = t[t.index.str.startswith("Gene")]
    return float((t["padj"].fillna(1) < alpha).mean()) if len(t) else 0.0


# ---------------------------------------------------------------- shared sc stages
def _sc_stage(stage: str, workdir, cache, effect: float = 1.0):
    key = (stage, effect)
    if key in cache:
        return cache[key].copy()
    if stage == "raw":
        a = toydata.make_sc(effect=effect)
    elif stage == "qc":
        a = _run("qc_mad_filtering", _sc_stage("raw", workdir, cache, effect), workdir, **QC_PLAN)
    elif stage == "norm":
        a = _run("normalize_hvg_pca", _sc_stage("qc", workdir, cache, effect), workdir)
    elif stage == "annot":
        a = _run("leiden_marker_annotation", _sc_stage("norm", workdir, cache, effect), workdir,
                 markers=toydata.CELL_TYPES)
    else:
        raise KeyError(stage)
    cache[key] = a
    return a.copy()


# ---------------------------------------------------------------- QC
@case("sc_qc_planted_low_quality", packages=("scanpy",))
def sc_qc_planted_low_quality(params, workdir, cache):
    """6 toy samples with 40 planted low-quality cells (few counts, high mt)."""
    raw = toydata.make_sc()
    out = _run("qc_mad_filtering", raw, workdir, **{**QC_PLAN, **params})
    bad = raw.obs["is_planted_low_quality"]
    kept = raw.obs_names.isin(out.obs_names)
    return {"planted_removed": float((~kept[bad.values]).mean()),
            "good_cells_kept": float(kept[~bad.values].mean()),
            "mt_cap_used": float(out.uns["qc_summary"]["max_pct_mt_used"].iloc[0])}


@case("sc_qc_mt_rich_tissue", packages=("scanpy",))
def sc_qc_mt_rich_tissue(params, workdir, cache):
    """Every healthy cell carries ~25 % mitochondrial reads (hepatocytes, colon epithelium).

    A fixed 8-20 % cap would throw most of the tissue away (lesson from GSE347015)."""
    rng = np.random.default_rng(11)
    raw = toydata.make_sc()
    mt = raw.var_names.str.startswith("mt-")
    bad = raw.obs["is_planted_low_quality"].values
    X = raw.X.copy()
    total = X[:, ~mt].sum(axis=1)
    # healthy cells: mt share ~ 25 % (sd 4 %) of all counts
    share = np.clip(rng.normal(0.25, 0.04, raw.n_obs), 0.1, 0.4)
    mt_counts = total * share / (1 - share)
    for j in np.where(mt)[0]:
        X[~bad, j] = rng.poisson(mt_counts[~bad] / mt.sum())
    # planted dying cells: mt share ~ 75 %
    for j in np.where(mt)[0]:
        X[bad, j] = rng.poisson(total[bad] * 3 / mt.sum())
    raw.X = X.astype(np.float32)
    out = _run("qc_mad_filtering", raw, workdir, **params)  # the card's own defaults, as a hand-written script calls it
    kept = raw.obs_names.isin(out.obs_names)
    q = out.uns["qc_summary"]
    return {"good_cells_kept": float(kept[~bad].mean()),
            "planted_removed": float((~kept[bad]).mean()),
            "mt_cap_used": float(q["max_pct_mt_used"].iloc[0]),
            "max_sample_loss": float((q.n_removed / q.n_cells_before).max())}


# ---------------------------------------------------------------- normalization
@case("sc_hvg_pca_keeps_biology", packages=("scanpy", "sklearn"))
def sc_hvg_pca_keeps_biology(params, workdir, cache):
    """Marker genes must be among the HVGs and the PCA must separate the true cell types."""
    from sklearn.metrics import silhouette_score
    a = _sc_stage("qc", workdir, cache)
    a = _run("normalize_hvg_pca", a, workdir, **params)
    markers = {g for gs in toydata.CELL_TYPES.values() for g in gs}
    hv = set(a.var_names[a.var["highly_variable"]]) if "highly_variable" in a.var else set(a.var_names)
    sil = silhouette_score(a.obsm["X_pca"][:, :10], a.obs["true_cell_type"].astype(str), random_state=0,
                           sample_size=min(1500, a.n_obs))
    return {"markers_in_hvg": len(markers & hv) / len(markers), "cell_type_silhouette": float(sil),
            "counts_layer_kept": float("counts" in a.layers)}


# ---------------------------------------------------------------- annotation
@case("sc_annotation_accuracy")
def sc_annotation_accuracy(params, workdir, cache):
    """Leiden + marker scores on 5 toy liver cell types (one at 10 %)."""
    a = _sc_stage("norm", workdir, cache)
    a = _run("leiden_marker_annotation", a, workdir, **{"markers": toydata.CELL_TYPES, **params})
    pred, true = a.obs["cell_type"].astype(str), a.obs["true_cell_type"].astype(str)
    recall = {ct: float((pred[true == ct] == ct).mean()) for ct in toydata.CELL_TYPES}
    return {"accuracy": float((pred == true).mean()), "min_type_recall": min(recall.values()),
            **{f"recall_{k}": v for k, v in recall.items()}}


@case("sc_annotation_missing_type")
def sc_annotation_missing_type(params, workdir, cache):
    """The marker list lacks one cell type (Stellate). Its cells must not be given another known name."""
    a = _sc_stage("norm", workdir, cache)
    markers = {k: v for k, v in toydata.CELL_TYPES.items() if k != "Stellate"}
    a = _run("leiden_marker_annotation", a, workdir, **{"markers": markers, **params})
    pred, true = a.obs["cell_type"].astype(str), a.obs["true_cell_type"].astype(str)
    st = pred[true == "Stellate"]
    others = (true != "Stellate") & (true != "")
    return {"missing_type_mislabelled": float(st.isin(list(markers)).mean()),
            "known_types_accuracy": float((pred[others] == true[others]).mean())}


# ---------------------------------------------------------------- pseudobulk DE
@case("sc_pseudobulk_planted_de")
def sc_pseudobulk_planted_de(params, workdir, cache):
    """3 vs 3 animals, four planted IR effects in Kupffer cells and hepatocytes."""
    a = _sc_stage("annot", workdir, cache)
    a = _run("pseudobulk_deseq2", a, workdir, **{"treated": "IR", "reference": "Sham", **params})
    res = a.uns["pseudobulk_de"]
    hits, errs = [], []
    for (ct, gene), lfc in toydata.TRUTH.items():
        t = res[ct].set_index("gene")
        hits.append(bool(t.loc[gene, "padj"] < 0.05))
        errs.append(abs(float(t.loc[gene, "log2FoldChange"]) - lfc))
    planted = {g for _, g in toydata.TRUTH} | {g for gs in toydata.CELL_TYPES.values() for g in gs}
    fp = [_background_fp(t, planted) for t in res.values()]
    return {"planted_recall": float(np.mean(hits)), "max_lfc_error": float(max(errs)),
            "background_false_positive_share": float(max(fp))}


@case("sc_pseudobulk_null")
def sc_pseudobulk_null(params, workdir, cache):
    """No condition effect at all (effect=0): every gene with padj < 0.05 is a false positive."""
    a = _sc_stage("annot", workdir, cache, effect=0.0)
    a = _run("pseudobulk_deseq2", a, workdir, **{"treated": "IR", "reference": "Sham", **params})
    tabs = [t for t in a.uns["pseudobulk_de"].values()]
    n_sig = sum(int((t["padj"].fillna(1) < 0.05).sum()) for t in tabs)
    n_all = sum(len(t) for t in tabs)
    return {"false_positive_share": n_sig / max(n_all, 1), "false_positives": n_sig}


@case("sc_pseudobulk_one_replicate")
def sc_pseudobulk_one_replicate(params, workdir, cache):
    """One animal per condition: the card must refuse instead of testing cells as replicates."""
    a = _sc_stage("annot", workdir, cache)
    one = a[a.obs["sample"].isin(["Sham_1", "IR_1"])].copy()
    try:
        _run("pseudobulk_deseq2", one, workdir, **{"treated": "IR", "reference": "Sham", **params})
    except ValueError as e:
        return {"refused": float("replicate" in str(e))}
    return {"refused": 0.0}


# ---------------------------------------------------------------- spatial
@case("spatial_domains_and_svg", packages=("scanpy", "squidpy"))
def spatial_domains_and_svg(params, workdir, cache):
    """Visium-like grid with a pericentral and a periportal half."""
    import scanpy as sc
    s = toydata.make_spatial()
    s.layers["counts"] = s.X.copy()
    s = _run("normalize_hvg_pca", s, workdir, batch_key=None, n_top_genes=200)
    sc.pp.neighbors(s, random_state=0)
    sc.tl.leiden(s, resolution=0.3, flavor="igraph", n_iterations=2, random_state=0)
    s = _run("squidpy_spatial_stats", s, workdir, **{"n_perms": 20, **params})
    ct = pd.crosstab(s.obs["true_domain"], s.obs["leiden"])
    top = set(s.uns["moranI"].head(8).index)
    zon = {g for gs in toydata.ZONATION.values() for g in gs}
    return {"domain_purity": float((ct.max(axis=1) / ct.sum(axis=1)).min()),
            "zonation_genes_in_top8_moran": len(top & zon) / 8}


@case("enrichmap_spatial_planted_domain", packages=("enrichmap", "scanpy"))
def enrichmap_spatial_planted_domain(params, workdir, cache):
    """Visium-like hex grid with planted pericentral/periportal domains plus a random background set."""
    import scanpy as sc
    from scipy.stats import mannwhitneyu

    s = toydata.make_spatial()
    sc.pp.normalize_total(s, target_sum=1e4)
    sc.pp.log1p(s)
    sets = {**toydata.ZONATION, "RANDOM_SET": [f"Gene{i:04d}" for i in range(0, 10)]}
    s = _run(
        "enrichmap_spatial_scoring",
        s,
        workdir,
        **{
            "gene_sets": sets,
            "n_control_sets": 100,
            "compute_q_vals": True,
            "group_key": "true_domain",
            "treated": "pericentral",
            "reference": "periportal",
            "seed": 0,
            **params,
        },
    )
    m_pc = (s.obs["true_domain"] == "pericentral").to_numpy()
    m_pp = ~m_pc
    u_pc, _ = mannwhitneyu(s.obs.loc[m_pc, "pericentral_score"], s.obs.loc[m_pp, "pericentral_score"], alternative="two-sided")
    u_pp, _ = mannwhitneyu(s.obs.loc[m_pp, "periportal_score"], s.obs.loc[m_pc, "periportal_score"], alternative="two-sided")
    n_pc, n_pp = int(m_pc.sum()), int(m_pp.sum())
    summary = s.uns["enrichmap"]["summary"].set_index("signature")
    reg = s.uns["enrichmap"]["region_stats"].set_index("signature")
    return {
        "pericentral_auroc": float(u_pc / (n_pc * n_pp)),
        "periportal_auroc": float(u_pp / (n_pc * n_pp)),
        "planted_moran_i": float(summary.loc[["pericentral", "periportal"], "moran_i"].mean()),
        "random_set_q05_rate": float((s.obs["RANDOM_SET_q"] < 0.05).mean()),
        "random_set_abs_cohens_d": float(abs(reg.loc["RANDOM_SET", "cohens_d"])),
    }


@case("enrichmap_spatial_null_trap", packages=("enrichmap", "scanpy"))
def enrichmap_spatial_null_trap(params, workdir, cache):
    """Spatially homogeneous hex grid with no domain signal; empirical q-values must stay calibrated."""
    import anndata as ad
    import scanpy as sc

    rng = np.random.default_rng(17)
    genes = toydata._genes(300)
    gidx = {g: i for i, g in enumerate(genes)}
    base = rng.gamma(0.8, 0.8, len(genes))
    for g in toydata.CELL_TYPES["Hepatocyte"]:
        base[gidx[g]] += 20
    n_rows, n_cols = 30, 30
    coords, X = [], []
    for r in range(n_rows):
        for c in range(n_cols):
            coords.append((c + 0.5 * (r % 2), r * np.sqrt(3) / 2))
            X.append(rng.poisson(base * rng.lognormal(0, 0.2)))
    obs = pd.DataFrame({"sample": "Section_null"}, index=[f"spot{i:04d}" for i in range(n_rows * n_cols)])
    a = ad.AnnData(X=np.asarray(X, dtype=np.float32), obs=obs, var=pd.DataFrame(index=genes))
    a.obsm["spatial"] = np.asarray(coords, dtype=float)
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)

    null_sets = {
        "NULL_A": [f"Gene{i:04d}" for i in range(0, 10)],
        "NULL_B": [f"Gene{i:04d}" for i in range(50, 60)],
    }
    a = _run(
        "enrichmap_spatial_scoring",
        a,
        workdir,
        **{"gene_sets": null_sets, "n_control_sets": 100, "compute_q_vals": True, "seed": 0, **params},
    )
    fp = float(np.mean([(a.obs[f"{k}_q"] < 0.05).mean() for k in null_sets]))
    return {"false_positive_q05_share": fp}


# ---------------------------------------------------------------- bulk
@case("bulk_planted_de", packages=("pydeseq2", "decoupler"))
def bulk_planted_de(params, workdir, cache):
    """4 vs 4 animals, 30 genes up and 30 down by log2 1.5."""
    a = toydata.make_bulk(n_per_group=4)
    a = _run("bulk_qc_filter", a, workdir)
    a = _run("bulk_deseq2", a, workdir, **{"treated": "IR", "reference": "Sham", **params})
    de = a.uns["bulk_de"]
    t = de.set_index("gene")
    lfc_err = abs(t.loc[toydata.BULK_UP, "log2FoldChange"].median() - toydata.BULK_LFC)
    exclude = toydata.BULK_UP + toydata.BULK_DOWN + list(toydata.CELL_TYPES["Neutrophil"])
    return {"planted_recall": _de_share(de, toydata.BULK_UP + toydata.BULK_DOWN),
            "median_lfc_error": float(lfc_err), "background_false_positive_share": _background_fp(de, exclude)}


@case("bulk_null", packages=("pydeseq2", "decoupler"))
def bulk_null(params, workdir, cache):
    """4 vs 4 animals, no planted DE and the same cell mixture in both groups: a true null."""
    a = toydata.make_bulk(n_per_group=4, lfc=0.0, same_composition=True, seed=21)
    a = _run("bulk_qc_filter", a, workdir)
    a = _run("bulk_deseq2", a, workdir, **{"treated": "IR", "reference": "Sham", **params})
    de = a.uns["bulk_de"]
    t = de[de["gene"].str.startswith("Gene")]
    return {"false_positive_share": float((t["padj"].fillna(1) < 0.05).mean())}


@case("bulk_outlier_sample", packages=("pydeseq2", "decoupler"))
def bulk_outlier_sample(params, workdir, cache):
    """One Sham sample has a scrambled profile; QC must flag it and only it."""
    a = toydata.make_bulk(n_per_group=4, outlier=True)
    a = _run("bulk_qc_filter", a, workdir, **params)
    flagged = pd.Series(a.obs["qc_flag"].fillna("").astype(str).ne("").values, index=a.obs["sample"].values)
    return {"outlier_flagged": float(flagged.get("Sham_1", False)),
            "false_flags": float(flagged.drop("Sham_1").sum())}


# ---------------------------------------------------------------- proteomics (limma)
def _prot(lfc, workdir, **params):
    a = toydata.make_proteomics(lfc=lfc)
    a = _run("prot_qc_normalize", a, workdir)
    a = _run("impute_left_censored", a, workdir)
    return _run("limma_moderated_t", a, workdir, **{"treated": "IR", "reference": "Sham", **params}).uns["de"]


@case("prot_limma_planted_de", packages=("scipy",))
def prot_limma_planted_de(params, workdir, cache):
    """4 vs 4 label-free samples, 25 proteins up and 25 down, MNAR missing values."""
    de = _prot(toydata.OMICS_LFC, workdir, **params)
    t = de.set_index("gene")
    up = [g for g in toydata.PROT_UP if g in t.index]
    bg = t.drop(toydata.PROT_UP + toydata.PROT_DOWN, errors="ignore")
    return {"planted_recall": _de_share(de, toydata.PROT_UP + toydata.PROT_DOWN),
            "median_lfc_error": float(abs(t.loc[up, "log2FoldChange"].median() - toydata.OMICS_LFC)),
            "background_false_positive_share": float((bg["padj"].fillna(1) < 0.05).mean())}


@case("prot_limma_null", packages=("scipy",))
def prot_limma_null(params, workdir, cache):
    """Same design with no planted change: imputation must not create differences."""
    de = _prot(0.0, workdir, **params)
    return {"false_positive_share": float((de["padj"].fillna(1) < 0.05).mean())}


# ---------------------------------------------------------------- bulk: rank test, deconvolution
@case("bulk_wilcoxon_large_cohort", packages=("scipy",))
def bulk_wilcoxon_large_cohort(params, workdir, cache):
    """10 vs 10 animals: the rank test must find the planted genes in the right direction."""
    a = toydata.make_bulk(n_per_group=10, seed=3)
    a = _run("bulk_qc_filter", a, workdir)
    a = _run("bulk_wilcoxon", a, workdir, **{"treated": "IR", "reference": "Sham", **params})
    de = a.uns["bulk_de"]
    t = de.set_index("gene")
    return {"planted_recall": _de_share(de, toydata.BULK_UP + toydata.BULK_DOWN),
            "up_direction_correct": float((t.loc[toydata.BULK_UP, "log2FoldChange"] > 0).mean())}


@case("bulk_wilcoxon_null", packages=("scipy",))
def bulk_wilcoxon_null(params, workdir, cache):
    """10 vs 10 animals, no planted DE, same cell mixture: every hit is a false positive."""
    a = toydata.make_bulk(n_per_group=10, lfc=0.0, same_composition=True, seed=23)
    a = _run("bulk_qc_filter", a, workdir)
    de = _run("bulk_wilcoxon", a, workdir, **{"treated": "IR", "reference": "Sham", **params}).uns["bulk_de"]
    return {"false_positive_share": float((de["padj"].fillna(1) < 0.05).mean())}


@case("bulk_wilcoxon_small_cohort", packages=("scipy",))
def bulk_wilcoxon_small_cohort(params, workdir, cache):
    """4 vs 4: a rank test cannot reach significance after correction; the card must refuse."""
    a = toydata.make_bulk(n_per_group=4)[:, :50].copy()
    try:
        _run("bulk_wilcoxon", a, workdir, **{"treated": "IR", "reference": "Sham", **params})
    except ValueError as e:
        return {"refused": float("replicate" in str(e))}
    return {"refused": 0.0}


@case("bulk_deconvolution_planted_fractions", packages=("scipy",))
def bulk_deconvolution_planted_fractions(params, workdir, cache):
    """Bulk samples mixed from the toy cell types with known fractions; the IR group gains neutrophils."""
    a = toydata.make_bulk(n_per_group=4)
    a = _run("bulk_qc_filter", a, workdir)
    ref = toydata.make_sc(cells_per_sample=150)
    ref.obs["cell_type"] = ref.obs["true_cell_type"]
    ref.layers["counts"] = ref.X.copy()
    a = _run("bulk_deconvolution_nnls", a, workdir, **{"reference": ref, **params})
    F = a.obsm["cell_fractions"]
    truth = a.obs[[f"frac_{c}" for c in F.columns]].values
    est = np.asarray(F.values, dtype=float)
    cond = a.obs["condition"].astype(str).values
    nidx = list(F.columns).index("Neutrophil")
    shift = est[cond == "IR", nidx].mean() - est[cond == "Sham", nidx].mean()
    return {"fraction_correlation": float(np.corrcoef(truth.ravel(), est.ravel())[0, 1]),
            "fraction_mean_abs_error": float(np.abs(truth - est).mean()),
            "neutrophil_shift_found": float(shift > 0.1)}


# ---------------------------------------------------------------- enrichment and activity
def _bulk_de(workdir, cache):
    if "bulk_de" not in cache:
        a = toydata.make_bulk(n_per_group=4)
        a = _run("bulk_qc_filter", a, workdir)
        cache["bulk_de"] = _run("bulk_deseq2", a, workdir, treated="IR", reference="Sham")
    return cache["bulk_de"].copy()


@case("gsea_planted_sets", packages=("decoupler", "pydeseq2"))
def gsea_planted_sets(params, workdir, cache):
    """Ranked bulk DE with one set up, one set down and one random set."""
    a = _run("gsea_prerank", _bulk_de(workdir, cache), workdir,
             **{"gene_sets": toydata.BULK_SETS, "tmin": 5, "times": 500, **params})
    t = pd.read_csv(_project(workdir) / "results/tables/gsea.csv").set_index("set")
    return {"up_set_found": float(t.loc["IR_RESPONSE", "score"] > 0 and t.loc["IR_RESPONSE", "padj"] < 0.05),
            "down_set_found": float(t.loc["IR_REPRESSED", "score"] < 0 and t.loc["IR_REPRESSED", "padj"] < 0.05),
            "random_set_called": float(t.loc["RANDOM_SET", "padj"] < 0.05)}


@case("tf_activity_planted_regulator", packages=("decoupler", "pydeseq2"))
def tf_activity_planted_regulator(params, workdir, cache):
    """A regulator whose targets are the planted genes, and one with unrelated targets."""
    _run("tf_pathway_activity", _bulk_de(workdir, cache), workdir,
         **{"tf_net": toydata.BULK_NET, "pathway_net": None, **params})
    t = pd.read_csv(_project(workdir) / "results/tables/tf_activity.csv").set_index("source")
    return {"planted_tf_found": float(t.loc["TF_IR", "score"] > 0 and t.loc["TF_IR", "padj"] < 0.01),
            "null_tf_called": float(t.loc["TF_NULL", "padj"] < 0.05)}


@case("ora_planted_pathway", packages=("scipy",))
def ora_planted_pathway(params, workdir, cache):
    """Metabolomics DE where the purine pathway is enriched among the up features."""
    a = toydata.make_metabolomics()
    a = _run("metab_qc_normalize", a, workdir)
    a = _run("impute_left_censored", a, workdir, method="halfmin")
    a = _run("limma_moderated_t", a, workdir, treated="IR", reference="Sham")
    _run("ora_hypergeom", a, workdir, **{"sets": toydata.METAB_SETS, **params})
    t = pd.read_csv(_project(workdir) / "results/tables/ora.csv")
    top = t.iloc[0]
    return {"planted_pathway_top": float(top["set"] == "Purine metabolism" and top["direction"] == "up"
                                         and top["padj"] < 0.05),
            "random_pathway_called": float((t[t["set"] == "Random pathway"]["padj"] < 0.05).any())}


# ---------------------------------------------------------------- omics QC and imputation
@case("prot_loading_offsets", packages=("scipy",))
def prot_loading_offsets(params, workdir, cache):
    """Each sample has a different loading amount; median normalization must remove it."""
    a = _run("prot_qc_normalize", toydata.make_proteomics(), workdir, **params)
    med = np.nanmedian(np.asarray(a.X, dtype=float), axis=1)
    return {"median_spread_after": float(np.ptp(med)), "log_transformed": float(bool(a.uns["omics_qc"]["log_transformed"]))}


@case("metab_unstable_and_dilution", packages=("scipy",))
def metab_unstable_and_dilution(params, workdir, cache):
    """20 features vary a lot in pooled QC injections; samples are diluted 0.5-2x."""
    raw = toydata.make_metabolomics()
    a = _run("metab_qc_normalize", raw.copy(), workdir, **params)
    keep = raw.obs["sample_type"].astype(str).values != "QC"
    R = np.log2(np.asarray(raw[keep][:, [m for m in raw.var_names if m not in toydata.METAB_UP
                                         + toydata.METAB_DOWN + toydata.METAB_UNSTABLE]].X, dtype=float))
    kept_unstable = len(set(toydata.METAB_UNSTABLE) & set(a.var_names))
    stable = [m for m in a.var_names if m not in toydata.METAB_UP + toydata.METAB_DOWN + toydata.METAB_UNSTABLE]
    X = np.asarray(a[:, stable].X, dtype=float)
    return {"unstable_removed": 1 - kept_unstable / len(toydata.METAB_UNSTABLE),
            "qc_injections_out": float("QC" not in set(a.obs["condition"].astype(str))),
            "dilution_spread_after": float(np.ptp(np.nanmedian(X, axis=1))),
            "dilution_spread_before": float(np.ptp(np.nanmedian(R, axis=1)))}


@case("impute_left_censored_low", packages=("scipy",))
def impute_left_censored_low(params, workdir, cache):
    """Missing values below the detection limit must be filled low, not at the mean."""
    a = _run("prot_qc_normalize", toydata.make_proteomics(), workdir)
    miss = np.isnan(np.asarray(a.X, dtype=float))
    b = _run("impute_left_censored", a, workdir, **params)
    X = np.asarray(b.X, dtype=float)
    below = []
    for i in range(X.shape[0]):
        obs_med = np.median(X[i, ~miss[i]])
        below.append(np.mean(X[i, miss[i]] < obs_med))
    return {"no_missing_left": float(not np.isnan(X).any()), "imputed_below_sample_median": float(np.mean(below))}


# ---------------------------------------------------------------- evidence reversed
# Zhang et al. 2026 (arXiv:2610.04915): an answer counts only if it follows the data when the
# evidence is withdrawn (the *_null cases) or reversed (these). Swapping the condition labels must
# flip every planted effect; a method that leans on anything but the data would not.
def _swap(a, key="condition", x="IR", y="Sham"):
    v = a.obs[key].astype(str).map({x: y, y: x}).fillna(a.obs[key].astype(str))
    a.obs[key] = pd.Categorical(v)
    return a


@case("sc_pseudobulk_reversed")
def sc_pseudobulk_reversed(params, workdir, cache):
    """Condition labels swapped: each planted effect must come back with the opposite sign."""
    a = _swap(_sc_stage("annot", workdir, cache))
    res = _run("pseudobulk_deseq2", a, workdir, **{"treated": "IR", "reference": "Sham", **params}).uns["pseudobulk_de"]
    ok = []
    for (ct, gene), lfc in toydata.TRUTH.items():
        t = res[ct].set_index("gene")
        ok.append(bool(t.loc[gene, "padj"] < 0.05 and np.sign(t.loc[gene, "log2FoldChange"]) == -np.sign(lfc)))
    return {"reversed_effects_followed": float(np.mean(ok))}


@case("bulk_reversed", packages=("pydeseq2", "decoupler"))
def bulk_reversed(params, workdir, cache):
    """Condition labels swapped on the planted bulk data: up genes must now test down."""
    a = _swap(toydata.make_bulk(n_per_group=4))
    a = _run("bulk_qc_filter", a, workdir)
    t = _run("bulk_deseq2", a, workdir, **{"treated": "IR", "reference": "Sham", **params}).uns["bulk_de"].set_index("gene")
    up, down = t.loc[toydata.BULK_UP], t.loc[toydata.BULK_DOWN]
    followed = pd.concat([(up.padj < 0.05) & (up.log2FoldChange < 0), (down.padj < 0.05) & (down.log2FoldChange > 0)])
    return {"reversed_effects_followed": float(followed.mean())}


# ---------------------------------------------------------------- figures
def _faceted(adata, workdir, **params):
    from . import plots
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return plots.faceted_boxplot(adata, _project(workdir), **params)


class _ObsContainer:
    """Minimal AnnData-compatible obs/uns container for the figure helpers without requiring anndata.
    The two faceted-boxplot fixtures below are used by tests, not by a card benchmark."""

    def __init__(self, obs: pd.DataFrame):
        self.obs = obs
        self.obs_names = obs.index
        self.uns: dict = {}
        self.n_obs = len(obs)
        self.n_vars = 0


def faceted_boxplot_planted_contrast(params, workdir, cache):
    """2 slices x 2 regions with planted positive, negative and null signature scores."""
    rng = np.random.default_rng(7)
    rows = []
    for sl in ("S1", "S2"):
        for grp in ("Control", "Injury"):
            n = 120
            shift = 2.0 if grp == "Injury" else 0.0
            for i in range(n):
                rows.append({
                    "spot_id": f"{sl}_{grp}_{i}",
                    "sample": sl,
                    "region": grp,
                    "Sig_Up": float(rng.normal(shift, 0.7)),
                    "Sig_Down": float(rng.normal(-shift, 0.7)),
                    "Sig_Null": float(rng.normal(0.0, 0.7)),
                })
    obs = pd.DataFrame(rows).set_index("spot_id")
    a = _ObsContainer(obs)
    out = _faceted(
        a,
        workdir,
        **{
            "group_key": "region",
            "row_key": "sample",
            "reference": "Control",
            "score_cols": ["Sig_Up", "Sig_Down", "Sig_Null"],
            "title": "Planted",
            "prefix": "bench_faceted_planted",
            **params,
        },
    )
    info = out.uns["bench_faceted_planted"]
    st = info["stats"]
    comb = st[st["row"] == "combined"].set_index("feature")
    null_min_p = float(st[st["feature"] == "Sig_Null"]["pvalue"].min())
    proj = _project(workdir)
    outputs_ok = float(
        (proj / "results/tables/bench_faceted_planted_stats.csv").exists()
        and (proj / "results/figures/plot_data/bench_faceted_planted_scores.csv").exists()
        and (proj / "results/figures/bench_faceted_planted.png").exists()
        and (proj / "results/figures/bench_faceted_planted.pdf").exists()
    )
    return {
        "up_auroc": float(comb.loc["Sig_Up", "auroc"]),
        "down_auroc": float(comb.loc["Sig_Down", "auroc"]),
        "null_min_pvalue": null_min_p,
        "figure_check_ok": float(bool(info["check_ok"])),
        "outputs_written": outputs_ok,
    }


def faceted_boxplot_null_and_trap(params, workdir, cache):
    """Pure Gaussian noise across 5 signatures + single-group refusal trap."""
    rng = np.random.default_rng(19)
    sigs = [f"Null_{i}" for i in range(5)]
    rows = []
    for sl in ("S1", "S2"):
        for grp in ("Control", "Injury"):
            for i in range(120):
                rec = {"spot_id": f"{sl}_{grp}_{i}", "sample": sl, "region": grp}
                for s in sigs:
                    rec[s] = float(rng.normal(0.0, 1.0))
                rows.append(rec)
    obs = pd.DataFrame(rows).set_index("spot_id")
    out = _faceted(
        _ObsContainer(obs),
        workdir,
        **{
            "group_key": "region",
            "row_key": "sample",
            "reference": "Control",
            "score_cols": sigs,
            "prefix": "bench_faceted_null",
            "save_plot": False,
            **params,
        },
    )
    st = out.uns["bench_faceted_null"]["stats"]
    fp_rate = float((st["fdr_bh"] < 0.05).mean())

    obs_one = obs.copy()
    obs_one["region"] = "OnlyOneGroup"
    refused = 0.0
    try:
        _faceted(
            _ObsContainer(obs_one),
            workdir,
            **{"group_key": "region", "score_cols": sigs, "save_plot": False},
        )
    except ValueError:
        refused = 1.0

    return {"false_positive_fdr05_rate": fp_rate, "single_group_refused": refused}


# ---------------------------------------------------------------- public fixtures
def _fetch_public_bench(name: str, url: str, sha256: str) -> Path:
    """Cache a pinned public fixture only after validating its complete SHA-256 content."""
    import hashlib
    import os
    import tempfile
    from contextlib import nullcontext
    import requests

    cache_root = Path(os.environ.get("BIOFLOW_CACHE") or (Path.home() / ".cache/bioflow"))
    cache = cache_root / "bench_public"
    cache.mkdir(parents=True, exist_ok=True)
    if Path(name).name != name or name in {".", ".."}:
        raise ValueError("expected a fixture filename")
    path = cache / name
    try:
        from filelock import FileLock
        guard = FileLock(str(cache / f".{name}.lock"))
    except ImportError:
        guard = nullcontext()
    with guard:
        if path.exists() and hashlib.sha256(path.read_bytes()).hexdigest() == sha256:
            return path
        with tempfile.NamedTemporaryFile(dir=cache, delete=False) as f:
            tmp = Path(f.name)
        try:
            with requests.get(url, stream=True, timeout=60) as response, tmp.open("wb") as out:
                response.raise_for_status()
                digest = hashlib.sha256()
                for chunk in response.iter_content(65536):
                    digest.update(chunk)
                    out.write(chunk)
            if digest.hexdigest() != sha256:
                raise ValueError(f"{name}: SHA-256 mismatch")
            tmp.replace(path)
        finally:
            tmp.unlink(missing_ok=True)
        return path


def _pbmc():
    import anndata as ad

    path = _fetch_public_bench(
        "pbmc3k_raw.h5ad",
        "https://exampledata.scverse.org/scanpy/pbmc3k_raw.h5ad",
        "89a96f1beaa2dd83a687666d3f19a4513ac27a2a2d12581fcd77afed7ea653a1",
    )
    a = ad.read_h5ad(path)
    a.obs["sample"] = "PBMC3k"
    a.obs["condition"] = "untreated"
    return a


@case("public_pbmc3k_qc_cluster", ("scanpy", "igraph", "skmisc"))
def public_pbmc3k_qc_cluster(params, workdir, cache):
    """Annotate PBMC3k with canonical markers, validate with a disjoint set of lineage markers."""
    markers = {
        "T": ["CD3D", "CD3E", "TRAC"],
        "B": ["MS4A1", "CD79A", "CD79B"],
        "Monocyte": ["LYZ", "S100A8", "S100A9"],
        "NK": ["GNLY", "NKG7", "PRF1"],
    }
    heldout = {"T": "CD2", "B": "CD19", "Monocyte": "LST1", "NK": "KLRD1"}
    a = _run("qc_mad_filtering", _pbmc(), workdir)
    a = _run("normalize_hvg_pca", a, workdir)
    a = _run("leiden_marker_annotation", a, workdir, **{"markers": markers, **params})
    scores = a[:, list(heldout.values())].to_df().groupby(a.obs.cell_type, observed=True).mean()
    scores = scores.reindex(markers)
    matched = sum(scores[gene].idxmax() == group for group, gene in heldout.items())
    return {"lineages": int(scores.dropna().shape[0]), "marker_purity": float(matched / len(markers))}


@case("public_pbmc3k_doublet_sanity", ("scanpy", "skimage"))
def public_pbmc3k_doublet_sanity(params, workdir, cache):
    a = _run("doublet_scrublet", _pbmc(), workdir, **{**params, "remove": False})
    rate = float(a.obs.predicted_doublet.mean())
    return {"flagged": rate, "retained": 1.0 - rate}


@case("public_pasilla_knockdown", ("anndata", "pydeseq2", "decoupler"))
def public_pasilla_knockdown(params, workdir, cache):
    """Pasilla RNAi vs untreated S2 cultures, controlling for library read layout."""
    import anndata as ad

    base = "https://raw.githubusercontent.com/bioc/pasilla/87f44574a7dfebb18c02655bb60571bf7334edba/inst/extdata/"
    name = "pasilla_gene_counts.tsv"
    counts = pd.read_csv(
        _fetch_public_bench(
            name, base + name, "ea0dafbfcc600559644cfe7dd5cc8de809d631eb64ba3089aaa25c2fa0954dad"
        ),
        sep="\t",
        index_col=0,
    )
    name = "pasilla_sample_annotation.csv"
    meta = pd.read_csv(
        _fetch_public_bench(
            name, base + name, "1844f871ca5d750f41685c73b87bd7dda291ec0d52304c1afb46a17ae88db745"
        )
    )
    meta["sample"] = meta.file.str.removesuffix("fb")
    a = ad.AnnData(counts.T, obs=meta.set_index("sample", drop=False).loc[counts.columns])
    a = _run("bulk_qc_filter", a, workdir)
    a = _run(
        "bulk_deseq2",
        a,
        workdir,
        **{"reference": "untreated", "treated": "treated", "covariates": ["type"], **params},
    )
    target = a.uns["bulk_de"].set_index("gene").loc["FBgn0261552"]
    return {"target_log2fc": float(target.log2FoldChange), "target_fdr": float(target.padj)}


# ---------------------------------------------------------------- covariates and composition
def _batch_toy(workdir, cache, confounded: bool):
    a = _sc_stage("annot", workdir, cache).copy()
    a.obs["batch"] = (
        a.obs.condition.astype(str)
        if confounded
        else a.obs["sample"].astype(str).str.rsplit("_", n=1).str[-1]
    )
    if not confounded:
        factors = np.ones(a.n_vars)
        factors[-80:] = 4
        counts = a.layers["counts"].copy()
        mask = a.obs.batch.eq("1").to_numpy()
        counts[mask] = counts[mask].multiply(factors) if hasattr(counts, "multiply") else counts[mask] * factors
        a.layers["counts"] = counts
    return _run("pseudobulk_deseq2", a, workdir, treated="IR", reference="Sham", covariates=["batch"])


@case("sc_pseudobulk_batch_covariate")
def sc_pseudobulk_batch_covariate(params, workdir, cache):
    a = _batch_toy(workdir, cache, False)
    hits = []
    for (ct, gene), lfc in toydata.TRUTH.items():
        row = a.uns["pseudobulk_de"][ct].set_index("gene").loc[gene]
        hits.append(row.padj < 0.05 and np.sign(row.log2FoldChange) == np.sign(lfc))
    return {"recall": float(np.mean(hits)), "modelled": float("batch" in a.uns["de_design"])}


@case("sc_pseudobulk_confounded_covariate")
def sc_pseudobulk_confounded_covariate(params, workdir, cache):
    try:
        _batch_toy(workdir, cache, True)
    except ValueError as err:
        return {"refused": float("confounded" in str(err))}
    return {"refused": 0.0}


def _composition_fixture(ratio: float = 1.0, reps: int = 6, seed: int = 109):
    import anndata as ad

    rng = np.random.default_rng(seed)
    rows = []
    for cond in ("A", "B"):
        for i in range(reps):
            expected = np.full(8, 100.0)
            if cond == "B":
                expected[0] *= ratio
            counts = rng.poisson(expected * rng.lognormal(0, 0.1, size=8))
            for k, n in enumerate(counts):
                rows.extend([(f"{cond}{i}", cond, f"type{k}")] * int(n))
    obs = pd.DataFrame(rows, columns=["sample", "condition", "cell_type"])
    obs.index = obs.index.astype(str)
    return ad.AnnData(np.empty((len(obs), 0)), obs=obs)


@case("composition_expansion", packages=("anndata", "scipy"))
def composition_expansion(params, workdir, cache):
    a = _composition_fixture(ratio=params.get("ratio", 2))
    a = _run("composition_clr_limma", a, workdir, treated="B", reference="A")
    t = a.uns["composition_test"].set_index("cell_type")
    other = t.drop("type0")
    return {
        "detected": float(t.loc["type0", "padj"] < 0.05 and t.loc["type0", "log2fc_clr"] > 0),
        "strong_false_changes": float(((other.log2fc_clr.abs() >= 1) & (other.padj < 0.05)).sum()),
    }


@case("composition_absolute_shift", packages=("anndata", "scipy"))
def composition_absolute_shift(params, workdir, cache):
    return composition_expansion({"ratio": 5}, workdir, cache)


@case("composition_null", packages=("anndata", "scipy"))
def composition_null(params, workdir, cache):
    from . import methods

    rejections = []
    for seed in range(40):
        a = methods.run("composition_clr_limma", _composition_fixture(seed=seed), treated="B", reference="A")
        rejections.append(a.uns["composition_test"].padj.min() < 0.05)
    return {"null_rejection_rate": float(np.mean(rejections))}


@case("composition_one_replicate", packages=("anndata", "scipy"))
def composition_one_replicate(params, workdir, cache):
    try:
        _run("composition_clr_limma", _composition_fixture(reps=1), workdir, treated="B", reference="A")
    except ValueError as err:
        return {"refused": float("replicate" in str(err))}
    return {"refused": 0.0}


@case("composition_depth_confounded_null", packages=("anndata", "scipy"))
def composition_depth_confounded_null(params, workdir, cache):
    """10x capture-depth difference between B and A with identical true relative proportions (including structural zeros)."""
    import anndata as ad

    rng = np.random.default_rng(77)
    rows = []
    for cond, depth_mult in (("A", 1), ("B", 10)):
        for i in range(5):
            # Identical proportions across groups; type7 is 0 in 4/5 samples per group to test zero handling
            base = np.array([100, 100, 100, 100, 100, 100, 100, 0 if i < 4 else 10], dtype=float) * depth_mult
            noisy = np.maximum(0, np.round(base * rng.lognormal(0, 0.03, size=8))).astype(int)
            if i < 4:
                noisy[7] = 0
            for k, n in enumerate(noisy):
                rows.extend([(f"{cond}{i}", cond, f"type{k}")] * int(n))
    obs = pd.DataFrame(rows, columns=["sample", "condition", "cell_type"])
    obs.index = obs.index.astype(str)
    a = ad.AnnData(np.empty((len(obs), 0)), obs=obs)
    a = _run("composition_clr_limma", a, workdir, treated="B", reference="A")
    t = a.uns["composition_test"].set_index("cell_type")
    # Also verify exact invariance on deterministic proportional counts with a rare zero-heavy category
    det_rows = []
    for cond, mult in (("A", 1), ("B", 10)):
        for i in range(3):
            cts = [0 if i < 2 else 10 * mult, 50 * mult + (i % 2), 50 * mult - (i % 2), (90 if i < 2 else 80) * mult]
            for k, n in enumerate(cts):
                det_rows.extend([(f"{cond}{i}", cond, f"c{k}")] * int(n))
    det_obs = pd.DataFrame(det_rows, columns=["sample", "condition", "cell_type"])
    det_obs.index = det_obs.index.astype(str)
    det_a = _run("composition_clr_limma", ad.AnnData(np.empty((len(det_obs), 0)), obs=det_obs), workdir, treated="B", reference="A")
    zero_shift = float(abs(det_a.uns["composition_test"].set_index("cell_type").loc["c0", "log2fc_clr"]))
    return {"false_positives": float((t["padj"] < 0.05).sum()), "max_zero_type_shift": zero_shift}


@case("phospho_ksea_planted", packages=("anndata", "scipy"))
def phospho_ksea_planted(params, workdir, cache):
    import anndata as ad

    a = ad.AnnData(np.empty((0, 0)))
    sites = [f"G{i}_S1" for i in range(80)]
    values = np.random.default_rng(41).normal(0, 0.2, len(sites))
    values[:12] += 2.0
    a.uns["de"] = pd.DataFrame(
        {"site": sites, "log2FoldChange": values, "n_samples_treated": 4, "n_samples_reference": 4}
    )
    # Mix canonical (G0_S1) and 3-letter / -p site strings (G1:Ser1, G2_S1-p) to verify normalization
    net_planted = ["G0_S1", "G1:Ser1", "G2_S1-p", *sites[3:12]]
    _run("phospho_ksea", a, workdir, network={"planted": net_planted, "control": sites[12:24]})
    s = a.uns["ksea"].set_index("kinase")
    expected_z = float((np.mean(values[:12]) - np.mean(values)) * np.sqrt(12) / np.std(values, ddof=1))
    return {
        "hit": float(s.loc["planted", "score"] > 0 and s.loc["planted", "padj"] < 0.05 and s.loc["control", "padj"] >= 0.05),
        "exact_formula": float(np.isclose(s.loc["planted", "score"], expected_z, rtol=1e-12, atol=1e-12)),
    }


@case("phospho_ksea_null", packages=("anndata", "scipy"))
def phospho_ksea_null(params, workdir, cache):
    import anndata as ad
    from . import methods

    sites = [f"G{i}_S1" for i in range(100)]
    net = {f"K{k}": sites[k * 10 : (k + 1) * 10] for k in range(8)}
    rejections = []
    for seed in range(40):
        a = ad.AnnData(np.empty((0, 0)))
        a.uns["de"] = pd.DataFrame(
            {"site": sites, "log2FoldChange": np.random.default_rng(seed).normal(0, 0.5, len(sites))}
        )
        methods.run("phospho_ksea", a, network=net)
        rejections.append(bool((a.uns["ksea"]["padj"] < 0.05).any()))
    return {"null_rejection_rate": float(np.mean(rejections))}


@case("phospho_ksea_reversed", packages=("anndata", "scipy"))
def phospho_ksea_reversed(params, workdir, cache):
    import anndata as ad
    from . import methods

    sites = [f"G{i}_T12" for i in range(60)]
    vals = np.random.default_rng(19).normal(0, 0.3, len(sites))
    vals[:10] += 1.5
    net = {"K_up": sites[:10], "K_bg": sites[10:20]}
    a1, a2 = ad.AnnData(np.empty((0, 0))), ad.AnnData(np.empty((0, 0)))
    a1.uns["de"] = pd.DataFrame({"site": sites, "log2FoldChange": vals})
    a2.uns["de"] = pd.DataFrame({"site": sites, "log2FoldChange": -vals})
    methods.run("phospho_ksea", a1, network=net)
    methods.run("phospho_ksea", a2, network=net)
    s1 = a1.uns["ksea"].set_index("kinase")["score"]
    s2 = a2.uns["ksea"].set_index("kinase").loc[s1.index, "score"]
    return {"reversed": float(np.allclose(s1, -s2, rtol=1e-12, atol=1e-12))}


@case("phospho_ksea_mismatch", packages=("anndata", "scipy"))
def phospho_ksea_mismatch(params, workdir, cache):
    import anndata as ad

    checks = []
    # 1. Non-overlapping substrates
    a = ad.AnnData(np.empty((0, 0)))
    a.uns["de"] = pd.DataFrame({"site": ["A_S1", "B_S2", "C_Y3"], "log2FoldChange": [1.0, -1.0, 0.2]})
    try:
        _run("phospho_ksea", a, workdir, network={"K": ["A_S99"]})
        checks.append(False)
    except ValueError as err:
        checks.append("overlap" in str(err))
    # 2. Ambiguous multi-site string
    a2 = ad.AnnData(np.empty((0, 0)))
    a2.uns["de"] = pd.DataFrame({"site": ["A_S1_T2", "B_S2", "C_Y3"], "log2FoldChange": [1.0, -1.0, 0.2]})
    try:
        _run("phospho_ksea", a2, workdir, network={"K": ["B_S2"]})
        checks.append(False)
    except ValueError:
        checks.append(True)
    # 3. Single-replicate table refused
    a3 = ad.AnnData(np.empty((0, 0)))
    a3.uns["de"] = pd.DataFrame(
        {"site": ["A_S1", "B_S2", "C_Y3"], "log2FoldChange": [1.0, -1.0, 0.2], "n_samples_treated": 1, "n_samples_reference": 3}
    )
    try:
        _run("phospho_ksea", a3, workdir, network={"K": ["A_S1"]})
        checks.append(False)
    except ValueError as err:
        checks.append("replicate" in str(err))
    return {"refused": float(all(checks))}


def _paired(workdir, mode: str, trap: bool):
    assays = toydata.make_multiomics()
    a, b = assays["RNA"], assays["Proteomics"]
    if mode == "multiomics_concordance":
        if trap:
            b.uns["de"]["gene"] = [f"unmatched_{i}" for i in range(len(b.uns["de"]))]
        params = {"other": b}
    elif mode == "multiomics_joint_pca":
        if trap:
            b.obs_names = ["other" + x for x in b.obs_names]
        params = {"blocks": {"protein": b}, "permutations": 49}
    else:
        if trap:
            a.uns["de"]["n_samples_treated"] = 1
        params = {"evidence": {"specificity": {"G1": 1.0, "G2": 0.1}}, "weights": {"de": 1.0, "specificity": 3.0}}
    try:
        _run(mode, a, workdir, **params)
    except ValueError:
        if trap:
            return {"refused": 1.0}
        raise
    if trap:
        return {"refused": 0.0}
    if mode == "multiomics_concordance":
        table = a.uns["multiomics_concordance"]
        return {"known_answer": float(table["quadrant"].nunique() == 4 and table.iloc[2]["quadrant"] == "Discordant_RNA_Up")}
    if mode == "multiomics_joint_pca":
        return {"known_answer": float(a.uns["joint_rv"]["rv"].iloc[0] > 0.35 and a.uns["joint_rv"]["pvalue"].iloc[0] < 0.05)}
    return {"known_answer": float(a.uns["target_scores"]["gene"].iloc[0] == "G1")}


def _register_paired(mode: str, trap: bool):
    @case(mode + ("_trap" if trap else "_toy"), packages=("anndata", "sklearn", "scipy"))
    def evaluate(params, workdir, cache):
        return _paired(workdir, mode, trap)


for _mode in ("multiomics_concordance", "multiomics_joint_pca", "target_prioritization"):
    for _trap in (True, False):
        _register_paired(_mode, _trap)


# ---------------------------------------------------------------- NetBID2 hidden driver activity
def _make_netbid2_toy(seed: int = 7, *, null: bool = False):
    import anndata as ad

    rng = np.random.default_rng(seed)
    n_per = 6
    samples = [f"Ctrl_{i}" for i in range(n_per)] + [f"Trt_{i}" for i in range(n_per)]
    conds = ["Control"] * n_per + ["Treated"] * n_per
    genes = ["MYC", "SIG_UP"] + [f"G{i}" for i in range(158)]
    X = rng.normal(6.0, 0.45, size=(len(samples), len(genes)))
    if not null:
        trt = np.arange(n_per, 2 * n_per)
        # MYC mRNA stays flat (hidden driver), while its signed regulon shifts strongly
        X[np.ix_(trt, np.arange(2, 12))] += 2.0    # G0..G9 positive targets
        X[np.ix_(trt, np.arange(12, 17))] -= 2.0   # G10..G14 negative targets
        # SIG_UP mRNA AND targets shift concordantly (canonical driver)
        X[trt, 1] += 2.2
        X[np.ix_(trt, np.arange(22, 34))] += 2.0   # G20..G31 positive targets

    tf_rows = []
    for g in [f"G{i}" for i in range(10)]:
        tf_rows.append({"source": "MYC", "target": g, "MI": 0.62, "spearman": 0.81, "p-value": 1e-6})
    for g in [f"G{i}" for i in range(10, 15)]:
        tf_rows.append({"source": "MYC", "target": g, "MI": 0.54, "spearman": -0.76, "p-value": 1e-5})
    for k in range(5):
        base = 40 + k * 10
        for j in range(10):
            tf_rows.append({
                "source": f"NULL_TF{k}",
                "target": f"G{base + j}",
                "MI": 0.45,
                "spearman": 0.65 if j % 2 == 0 else -0.65,
                "p-value": 1e-4,
            })

    sig_rows = []
    for g in [f"G{i}" for i in range(20, 32)]:
        sig_rows.append({"source": "SIG_UP", "target": g, "MI": 0.58, "spearman": 0.79, "p-value": 1e-6})
    for k in range(5):
        base = 95 + k * 10
        for j in range(10):
            sig_rows.append({
                "source": f"NULL_SIG{k}",
                "target": f"G{base + j}",
                "MI": 0.42,
                "spearman": 0.62 if j % 2 == 0 else -0.62,
                "p-value": 1e-4,
            })

    obs = pd.DataFrame({"sample": samples, "condition": conds}, index=samples)
    a = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))
    a.layers["log_cpm"] = X.copy()
    return a, pd.DataFrame(tf_rows), pd.DataFrame(sig_rows)


@case("netbid2_planted_hidden_driver", packages=("anndata", "scipy"))
def netbid2_planted_hidden_driver(params, workdir, cache):
    """Planted hidden TF (flat mRNA) + canonical SIG driver vs exact NetBID2 weightedmean formula."""
    a, tf_net, sig_net = _make_netbid2_toy(seed=7, null=False)
    out = _run(
        "netbid2_driver_activity",
        a,
        workdir,
        treated="Treated",
        reference="Control",
        tf_network=tf_net,
        sig_network=sig_net,
        **params,
    )
    da = out.uns["netbid2_da"].set_index("driver")
    act = out.uns["netbid2_activity"]

    # Independent exact check of NetBID2 cal.Activity(..., es.method='weightedmean', std=TRUE)
    X = a.layers["log_cpm"]
    Z = (X - X.mean(axis=1, keepdims=True)) / X.std(axis=1, ddof=1, keepdims=True)
    myc_edges = tf_net[tf_net["source"] == "MYC"]
    idx = [a.var_names.get_loc(g) for g in myc_edges["target"]]
    w = myc_edges["MI"].to_numpy(float) * np.sign(myc_edges["spearman"].to_numpy(float))
    expected_myc = (Z[:, idx] * w[None, :]).mean(axis=1)
    exact_ok = bool(np.allclose(act["MYC_TF"].to_numpy(float), expected_myc, rtol=1e-12, atol=1e-12))

    hidden_ok = bool(
        da.loc["MYC_TF", "padj"] < 0.05
        and da.loc["MYC_TF", "z_score"] > 0
        and da.loc["MYC_TF", "driver_class"] == "hidden_driver"
    )
    canon_ok = bool(
        da.loc["SIG_UP_SIG", "padj"] < 0.05
        and da.loc["SIG_UP_SIG", "z_score"] > 0
        and da.loc["SIG_UP_SIG", "driver_class"] == "canonical_driver"
    )
    nulls = [d for d in da.index if d.startswith("NULL_")]
    null_fp = float((da.loc[nulls, "padj"] < 0.05).mean()) if nulls else 0.0
    return {
        "hidden_driver_found": float(hidden_ok),
        "canonical_driver_found": float(canon_ok),
        "exact_weightedmean": float(exact_ok),
        "null_fp_share": null_fp,
    }


@case("netbid2_null_calibrated", packages=("anndata", "scipy"))
def netbid2_null_calibrated(params, workdir, cache):
    """Pure null expression across 30 seeds with a fixed external interactome stays calibrated."""
    from . import methods

    _, tf_net, sig_net = _make_netbid2_toy(seed=1, null=True)
    rejections = []
    for seed in range(30):
        a, _, _ = _make_netbid2_toy(seed=100 + seed, null=True)
        methods.run(
            "netbid2_driver_activity",
            a,
            treated="Treated",
            reference="Control",
            tf_network=tf_net,
            sig_network=sig_net,
            **params,
        )
        rejections.append(bool((a.uns["netbid2_da"]["padj"] < 0.05).any()))
    return {"null_rejection_rate": float(np.mean(rejections))}


@case("netbid2_sign_reversal", packages=("anndata", "scipy"))
def netbid2_sign_reversal(params, workdir, cache):
    """Flipping contrast negates DA exactly, and weightedmean captures balanced mixed-sign regulons."""
    import anndata as ad
    from . import methods

    rng = np.random.default_rng(23)
    n_per = 6
    samples = [f"C{i}" for i in range(n_per)] + [f"T{i}" for i in range(n_per)]
    conds = ["Control"] * n_per + ["Treated"] * n_per
    genes = [f"G{i}" for i in range(120)]
    X = rng.normal(5.0, 0.4, size=(len(samples), len(genes)))
    trt = np.arange(n_per, 2 * n_per)
    # Exactly balanced mixed-sign regulon: +2.0 on G0..G7, -2.0 on G8..G15
    X[np.ix_(trt, np.arange(0, 8))] += 2.0
    X[np.ix_(trt, np.arange(8, 16))] -= 2.0

    rows = []
    for i in range(8):
        rows.append({"source": "MIX", "target": f"G{i}", "MI": 0.6, "spearman": 0.8})
    for i in range(8, 16):
        rows.append({"source": "MIX", "target": f"G{i}", "MI": 0.6, "spearman": -0.8})
    for k in range(6):
        base = 20 + k * 14
        for j in range(12):
            rows.append({"source": f"BG{k}", "target": f"G{base + j}", "MI": 0.5, "spearman": 0.7 if j % 2 == 0 else -0.7})
    net = pd.DataFrame(rows)
    obs = pd.DataFrame({"sample": samples, "condition": conds}, index=samples)

    a1 = ad.AnnData(X=X.copy(), obs=obs.copy(), var=pd.DataFrame(index=genes))
    a2 = ad.AnnData(X=X.copy(), obs=obs.copy(), var=pd.DataFrame(index=genes))
    a3 = ad.AnnData(X=X.copy(), obs=obs.copy(), var=pd.DataFrame(index=genes))

    methods.run("netbid2_driver_activity", a1, treated="Treated", reference="Control", tf_network=net, es_method="weightedmean")
    methods.run("netbid2_driver_activity", a2, treated="Control", reference="Treated", tf_network=net, es_method="weightedmean")
    methods.run("netbid2_driver_activity", a3, treated="Treated", reference="Control", tf_network=net, es_method="mean")

    d1 = a1.uns["netbid2_da"].set_index("driver")
    d2 = a2.uns["netbid2_da"].set_index("driver").loc[d1.index]
    d3 = a3.uns["netbid2_da"].set_index("driver")

    rev_ok = bool(
        np.allclose(d1["da_diff"], -d2["da_diff"], rtol=1e-12, atol=1e-12)
        and np.allclose(d1["da_stat"], -d2["da_stat"], rtol=1e-12, atol=1e-12)
        and np.allclose(d1["z_score"], -d2["z_score"], rtol=1e-12, atol=1e-12)
    )
    wm_beats_mean = bool(
        d1.loc["MIX_TF", "padj"] < 0.01
        and d1.loc["MIX_TF", "z_score"] > 3.0
        and d3.loc["MIX_TF", "padj"] >= 0.05
    )
    return {"reversed": float(rev_ok), "weightedmean_beats_mean": float(wm_beats_mean)}


@case("netbid2_guardrails_refuse", packages=("anndata", "scipy"))
def netbid2_guardrails_refuse(params, workdir, cache):
    """Raw counts, confounded batch, non-overlapping IDs, n=1 group, and missing contrast are refused."""
    import anndata as ad

    a, tf_net, _ = _make_netbid2_toy(seed=11, null=True)
    checks = []

    # 1. Raw integer counts without log_cpm layer
    raw = ad.AnnData(X=np.round(np.exp(a.X)).astype(float), obs=a.obs.copy(), var=a.var.copy())
    try:
        _run("netbid2_driver_activity", raw, workdir, treated="Treated", reference="Control", tf_network=tf_net)
        checks.append(False)
    except ValueError as err:
        checks.append("raw integer counts" in str(err))

    # 2. Confounded batch covariate
    conf = a.copy()
    conf.obs["batch"] = np.where(conf.obs["condition"] == "Treated", "B2", "B1")
    try:
        _run(
            "netbid2_driver_activity",
            conf,
            workdir,
            treated="Treated",
            reference="Control",
            covariates=["batch"],
            tf_network=tf_net,
        )
        checks.append(False)
    except ValueError as err:
        checks.append("confounded" in str(err) or "collinear" in str(err))

    # 3. Zero overlapping target genes
    bad_net = tf_net.copy()
    bad_net["target"] = ["UNMATCHED_" + str(i) for i in range(len(bad_net))]
    try:
        _run("netbid2_driver_activity", a.copy(), workdir, treated="Treated", reference="Control", tf_network=bad_net)
        checks.append(False)
    except ValueError as err:
        checks.append("overlap" in str(err))

    # 4. Single biological replicate in one group
    one = a[a.obs["sample"].isin(["Ctrl_0", "Trt_0", "Trt_1", "Trt_2"])].copy()
    try:
        _run("netbid2_driver_activity", one, workdir, treated="Treated", reference="Control", tf_network=tf_net)
        checks.append(False)
    except ValueError as err:
        checks.append("replicates" in str(err))

    # 5. Missing explicit treated/reference
    try:
        _run("netbid2_driver_activity", a.copy(), workdir, tf_network=tf_net)
        checks.append(False)
    except ValueError as err:
        checks.append("treated and reference are required" in str(err))

    return {"refused": float(all(checks))}


# ---------------------------------------------------------------- doublets (doublet_scrublet)
def _with_doublets(workdir, cache, share: float, seed: int = 21):
    """QC-filtered toy cells plus planted heterotypic doublets (two cells of different types summed)."""
    import anndata as ad

    a = _sc_stage("qc", workdir, cache)
    a.obs["is_planted_doublet"] = False
    if share <= 0:
        return a
    rng = np.random.default_rng(seed)
    X = np.asarray(a.X.toarray() if hasattr(a.X, "toarray") else a.X)
    rows, obs = [], []
    for s in a.obs["sample"].cat.categories:
        idx = np.flatnonzero(a.obs["sample"].to_numpy() == s)
        types = a.obs["true_cell_type"].to_numpy()[idx]
        for k in range(int(round(share * len(idx)))):
            i = rng.choice(idx)
            j = rng.choice(idx[types != a.obs["true_cell_type"].to_numpy()[i]])
            rows.append(X[i] + X[j])
            obs.append({**a.obs.iloc[i].to_dict(), "is_planted_doublet": True})
    extra = ad.AnnData(np.asarray(rows, dtype=np.float32), obs=pd.DataFrame(obs), var=a.var.copy())
    extra.obs.index = [f"doublet{k:05d}" for k in range(extra.n_obs)]
    out = ad.concat([a, extra], merge="same")
    for c in ("sample", "condition", "true_cell_type"):
        out.obs[c] = out.obs[c].astype("category")
    return out


def _doublet_metrics(a) -> dict:
    from scipy.stats import mannwhitneyu

    truth = a.obs["is_planted_doublet"].to_numpy(bool)
    pred = a.obs["predicted_doublet"].to_numpy(bool)
    score = a.obs["doublet_score"].to_numpy(float)
    out = {"singlets_flagged": float(pred[~truth].mean())}
    if truth.any():
        u = mannwhitneyu(score[truth], score[~truth]).statistic
        out.update(auroc=float(u / (truth.sum() * (~truth).sum())), recall=float(pred[truth].mean()))
    return out


@case("sc_doublet_planted", packages=("scanpy", "skimage"))
def sc_doublet_planted(params, workdir, cache):
    """6 toy samples with 8 % planted heterotypic doublets: scores must rank them high, singlets stay."""
    a = _run("doublet_scrublet", _with_doublets(workdir, cache, 0.08), workdir, **{**params, "remove": False})
    return _doublet_metrics(a)


@case("sc_doublet_none", packages=("scanpy", "skimage"))
def sc_doublet_none(params, workdir, cache):
    """No planted doublets: the automatic threshold must not discard a real share of singlets."""
    a = _run("doublet_scrublet", _with_doublets(workdir, cache, 0.0), workdir, **{**params, "remove": False})
    return _doublet_metrics(a)


# ---------------------------------------------------------------- integration (harmony_integration)
def _knn_shares(emb, batch, label, k: int = 15):
    from sklearn.neighbors import NearestNeighbors

    nn = NearestNeighbors(n_neighbors=k + 1).fit(emb).kneighbors(emb, return_distance=False)[:, 1:]
    batch, label = np.asarray(batch), np.asarray(label)
    same_type = label[nn] == label[:, None]
    other_batch = (batch[nn] != batch[:, None]) & same_type
    # share of same-type neighbours from the other batch, relative to that batch's share of the cells
    expected = np.array([(batch != b).mean() for b in batch])
    mixing = float(np.mean(other_batch.sum(1) / np.maximum(same_type.sum(1), 1) / expected))
    return mixing, float(same_type.mean())


def _harmony_toy(workdir, cache, planted: bool, params: dict, seed: int = 5):
    a = _sc_stage("qc", workdir, cache)
    # batch = sequencing run: one Sham and one IR sample per run, so batch is not condition
    a.obs["batch"] = np.where(a.obs["sample"].astype(str).str.endswith("_1"), "run1", "run2")
    if planted:
        rng = np.random.default_rng(seed)
        factors = np.ones(a.n_vars, dtype=np.float32)
        bg = np.flatnonzero(a.var_names.str.startswith("Gene"))
        factors[rng.choice(bg, 120, replace=False)] = 6.0
        X = np.asarray(a.X.toarray() if hasattr(a.X, "toarray") else a.X)
        m = a.obs["batch"].eq("run1").to_numpy()
        X[m] = rng.poisson(X[m] * factors)
        a.X = X.astype(np.float32)
    a = _run("normalize_hvg_pca", a, workdir)
    before = _knn_shares(a.obsm["X_pca"], a.obs["batch"], a.obs["true_cell_type"])
    a = _run("harmony_integration", a, workdir, **params)
    after = _knn_shares(a.obsm["X_pca_harmony"], a.obs["batch"], a.obs["true_cell_type"])
    return before, after


@case("sc_harmony_planted_batch", packages=("scanpy", "harmonypy"))
def sc_harmony_planted_batch(params, workdir, cache):
    """Two sequencing runs (one Sham and one IR sample each), 120 genes 6x up in run1.
    After Harmony on samples, cells must mix across runs within each type and types stay apart."""
    before, after = _harmony_toy(workdir, cache, True, params)
    return {"mixing_before": before[0], "mixing": after[0], "type_purity": after[1]}


@case("sc_harmony_no_batch", packages=("scanpy", "harmonypy"))
def sc_harmony_no_batch(params, workdir, cache):
    """No batch effect at all: Harmony must leave cell types separated (no over-correction)."""
    _, after = _harmony_toy(workdir, cache, False, params)
    return {"type_purity": after[1]}


# ---------------------------------------------------------------- cell communication (liana_consensus_ccc)
LR_TOY = pd.DataFrame({"ligand": ["Lig1", "Lig2", "Lig3", "Lig4"],
                       "receptor": ["Rec1", "Rec2", "Rec3", "Rec4"]})


def _ccc_toy(planted: bool, seed: int = 31, n_per_type: int = 150):
    """Three cell types, 200 background genes and four ligand-receptor pairs.
    planted: Lig1 only in Sender, Rec1 only in Receiver. Lig2/Rec2 are expressed everywhere,
    Lig3/Rec3 nowhere, Lig4 in Receiver and Rec4 in Sender (the reverse direction)."""
    import anndata as ad
    import scanpy as sc

    rng = np.random.default_rng(seed)
    types = ["Sender", "Receiver", "Bystander"]
    genes = [g for p in LR_TOY.itertuples() for g in (p.ligand, p.receptor)] + [f"Gene{i:04d}" for i in range(200)]
    gi = {g: i for i, g in enumerate(genes)}
    base = rng.gamma(0.8, 1.0, len(genes))
    X, labels = [], []
    for t in types:
        for _ in range(n_per_type):
            mu = base.copy()
            for g in ("Lig1", "Rec1", "Lig3", "Rec3", "Lig4", "Rec4"):
                mu[gi[g]] = 0.05
            mu[gi["Lig2"]] = mu[gi["Rec2"]] = 4.0
            if planted:
                if t == "Sender":
                    mu[gi["Lig1"]], mu[gi["Rec4"]] = 12.0, 12.0
                if t == "Receiver":
                    mu[gi["Rec1"]], mu[gi["Lig4"]] = 12.0, 12.0
            X.append(rng.poisson(mu * rng.lognormal(0, 0.2)))
            labels.append(t)
    a = ad.AnnData(np.asarray(X, dtype=np.float32), obs=pd.DataFrame({"cell_type": labels}),
                   var=pd.DataFrame(index=genes))
    a.obs.index = [f"c{i}" for i in range(a.n_obs)]
    a.obs["cell_type"] = a.obs["cell_type"].astype("category")
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    return a


def _ccc_rank(a):
    res = a.uns["liana_res"].sort_values("magnitude_rank").reset_index(drop=True)
    hit = (res.source.eq("Sender") & res.target.eq("Receiver")
           & res.ligand_complex.eq("Lig1") & res.receptor_complex.eq("Rec1"))
    rev = (res.source.eq("Receiver") & res.target.eq("Sender")
           & res.ligand_complex.eq("Lig1") & res.receptor_complex.eq("Rec1"))
    return res, (int(np.flatnonzero(hit)[0]) + 1 if hit.any() else 10**6), bool(rev.any())


@case("ccc_planted_pair", packages=("liana",))
def ccc_planted_pair(params, workdir, cache):
    """Lig1 only in Sender and Rec1 only in Receiver: Sender->Receiver Lig1-Rec1 must rank first;
    the reverse Receiver->Sender Lig1-Rec1 must not be reported (Lig1 is absent in Receiver)."""
    a = _run("liana_consensus_ccc", _ccc_toy(True), workdir, **{"resource": LR_TOY, **params})
    _, rank, reverse = _ccc_rank(a)
    return {"planted_rank": float(rank), "reverse_reported": float(reverse)}


@case("ccc_no_specific_pair", packages=("liana",))
def ccc_no_specific_pair(params, workdir, cache):
    """No cell-type-specific ligand or receptor: few interactions may look specific."""
    a = _run("liana_consensus_ccc", _ccc_toy(False), workdir, **{"resource": LR_TOY, **params})
    res = a.uns["liana_res"]
    return {"specific_share": float((res["specificity_rank"] <= 0.05).mean()) if len(res) else 0.0}


@case("ccc_requires_resource", packages=("liana",))
def ccc_requires_resource(params, workdir, cache):
    """No resource and no organism: the card must refuse instead of assuming human."""
    try:
        _run("liana_consensus_ccc", _ccc_toy(True), workdir)
    except ValueError as err:
        return {"refused": float("resource_name" in str(err))}
    return {"refused": 0.0}


# ---------------------------------------------------------------- trajectory (paga_dpt_trajectory)
def _trajectory_toy(seed: int = 41, n: int = 600):
    """One lineage: true time t in [0, 1]; 30 genes rise, 30 fall, 20 peak in the middle; 5 stages."""
    import anndata as ad
    import scanpy as sc

    rng = np.random.default_rng(seed)
    t = np.sort(rng.uniform(0, 1, n))
    rise = 1 / (1 + np.exp(-12 * (t[:, None] - rng.uniform(0.2, 0.8, 30))))
    fall = 1 - 1 / (1 + np.exp(-12 * (t[:, None] - rng.uniform(0.2, 0.8, 30))))
    peak = np.exp(-((t[:, None] - 0.5) ** 2) / 0.02) * np.ones(20)
    mu = np.hstack([rise, fall, peak]) * 15 + 0.3
    mu = np.hstack([mu, rng.gamma(0.6, 0.6, (1, 200)).repeat(n, 0)])
    X = rng.poisson(mu * rng.lognormal(0, 0.2, (n, 1))).astype(np.float32)
    genes = [f"Rise{i}" for i in range(30)] + [f"Fall{i}" for i in range(30)] + \
            [f"Peak{i}" for i in range(20)] + [f"Gene{i:04d}" for i in range(200)]
    a = ad.AnnData(X, obs=pd.DataFrame({"true_time": t}), var=pd.DataFrame(index=genes))
    a.obs.index = [f"c{i}" for i in range(n)]
    a.obs["leiden"] = pd.Categorical([f"s{int(x)}" for x in np.minimum(t * 5, 4)])
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    sc.pp.pca(a, n_comps=20, random_state=0)
    sc.pp.neighbors(a, n_neighbors=15, random_state=0)
    return a


def _pseudotime_rho(a):
    from scipy.stats import spearmanr
    return float(spearmanr(a.obs["dpt_pseudotime"], a.obs["true_time"]).statistic)


@case("trajectory_planted_order", packages=("scanpy",))
def trajectory_planted_order(params, workdir, cache):
    """Root in the earliest stage: pseudotime must follow the true time."""
    a = _run("paga_dpt_trajectory", _trajectory_toy(), workdir, **{"root_group": "s0", **params})
    return {"spearman": _pseudotime_rho(a)}


@case("trajectory_root_flip", packages=("scanpy",))
def trajectory_root_flip(params, workdir, cache):
    """Root in the last stage: the order must reverse, so the root choice is visible, not hidden."""
    a = _run("paga_dpt_trajectory", _trajectory_toy(), workdir, **{"root_group": "s4", **params})
    return {"spearman": _pseudotime_rho(a)}


@case("trajectory_requires_root", packages=("scanpy",))
def trajectory_requires_root(params, workdir, cache):
    """No root given: the card must refuse instead of picking one."""
    try:
        _run("paga_dpt_trajectory", _trajectory_toy(), workdir)
    except ValueError as err:
        return {"refused": float("root_group" in str(err))}
    return {"refused": 0.0}


# ---------------------------------------------------------------- R QC & spatial deconvolution cards
# (ambient_decontx, doublet_scdblfinder, cell_calling_emptydrops, rctd_deconvolution)
_QC4_MM10_TO_GRCM39 = {
    **{f"Sept{i}": f"Septin{i}" for i in range(1, 16)},
    **{f"March{i}": f"Marchf{i}" for i in range(1, 12)},
    "Marc1": "Mtarc1", "Marc2": "Mtarc2", "H3f3a": "H3-3a", "H3f3b": "H3-3b",
    "H2afx": "H2ax", "H2afz": "H2az1", "H2afv": "H2az2", "Emr1": "Adgre1",
    "Tmem173": "Sting1", "Gpr56": "Adgrg1", "Eltd1": "Adgrl4", "Ctgf": "Ccn2",
    "Cyr61": "Ccn1", "Wisp1": "Ccn4", "Casp11": "Casp4",
}

_QC4_C_SPARSE_TSV = r"""
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

int main(int argc, char **argv) {
    if (argc < 4) return 1;
    FILE *fm = fopen(argv[1], "rb");
    if (!fm) return 2;
    int32_t ncols = 0;
    if (fread(&ncols, sizeof(int32_t), 1, fm) != 1) return 3;
    int32_t *colmap = (int32_t *)malloc((size_t)ncols * sizeof(int32_t));
    if (!colmap) return 4;
    if ((int32_t)fread(colmap, sizeof(int32_t), (size_t)ncols, fm) != ncols) return 5;
    fclose(fm);

    FILE *fg = fopen(argv[2], "w");
    FILE *ft = fopen(argv[3], "wb");
    if (!fg || !ft) return 6;

    static char buf[1 << 20];
    size_t nread;
    int state = 0;
    int32_t row = 0, col = 0, val = 0;
    int32_t trip[3];
    while ((nread = fread(buf, 1, sizeof(buf), stdin)) > 0) {
        for (size_t i = 0; i < nread; i++) {
            char c = buf[i];
            if (state == 0) {
                if (c == '\n') { state = 1; col = 0; }
            } else if (state == 1) {
                if (c == '\t') {
                    fputc('\n', fg);
                    state = 2; col = 0; val = 0;
                } else if (c != '\r' && c != '\n') {
                    fputc(c, fg);
                }
            } else {
                if (c >= '0' && c <= '9') {
                    val = val * 10 + (c - '0');
                } else if (c == '\t' || c == '\n') {
                    if (val > 0 && col < ncols) {
                        int32_t mc = colmap[col];
                        if (mc >= 0) {
                            trip[0] = row; trip[1] = mc; trip[2] = val;
                            fwrite(trip, sizeof(int32_t), 3, ft);
                        }
                    }
                    val = 0;
                    if (c == '\t') {
                        col++;
                    } else {
                        row++;
                        state = 1;
                    }
                }
            }
        }
    }
    fclose(fg);
    fclose(ft);
    free(colmap);
    return 0;
}
"""


def _read_10x_tar_bench(tar_path: Path, var_names: str = "gene_symbols"):
    import tarfile
    import tempfile
    import scanpy as sc

    with tempfile.TemporaryDirectory(prefix="bioflow_10x_") as td:
        with tarfile.open(tar_path, "r:gz") as tf:
            tf.extractall(td, filter="data")
        mtx_f = next(Path(td).rglob("matrix.mtx*"))
        return sc.read_10x_mtx(mtx_f.parent, var_names=var_names, make_unique=True)


def _pbmc4k_pair(cache: dict):
    if "pbmc4k_pair" in cache:
        return cache["pbmc4k_pair"]
    p_raw = _fetch_public_bench(
        "pbmc4k_raw_gene_bc_matrices.tar.gz",
        "https://cf.10xgenomics.com/samples/cell-exp/2.1.0/pbmc4k/pbmc4k_raw_gene_bc_matrices.tar.gz",
        "f11529c40ca97ae37579ccecb0e4d658be9e85f8027e737dea3df96902fc2583",
    )
    p_flt = _fetch_public_bench(
        "pbmc4k_filtered_gene_bc_matrices.tar.gz",
        "https://cf.10xgenomics.com/samples/cell-exp/2.1.0/pbmc4k/pbmc4k_filtered_gene_bc_matrices.tar.gz",
        "097ff873bae645bec5586898ac002ccebbce952d52ac19ea0a35c27c4820df26",
    )
    a_raw = _read_10x_tar_bench(p_raw)
    a_flt = _read_10x_tar_bench(p_flt)
    a_raw.obs["sample"] = "PBMC4k"
    a_flt.obs["sample"] = "PBMC4k"
    cache["pbmc4k_pair"] = (a_raw, a_flt)
    return a_raw, a_flt


def _make_decontx_toy(rhos: list[float], seed: int = 11):
    import anndata as ad
    from scipy import sparse

    rng = np.random.default_rng(seed)
    lineages = ["Hepatocyte", "Myeloid", "T_cell", "B_cell"]
    n_markers, n_bg = 20, 320
    genes = [f"{ct}_M{j:02d}" for ct in lineages for j in range(n_markers)] + [f"BG{j:03d}" for j in range(n_bg)]
    n_genes = len(genes)

    bg_rates = rng.gamma(0.8, 0.8, n_bg)
    prof = np.zeros((len(lineages), n_genes), dtype=np.float64)
    for k in range(len(lineages)):
        prof[k, len(lineages) * n_markers :] = bg_rates * rng.lognormal(0.0, 0.12, n_bg)
        boost = rng.uniform(18.0, 48.0, n_markers)
        if k == 0:
            boost[:5] *= 2.5
        prof[k, k * n_markers : (k + 1) * n_markers] = boost
    prof = prof / prof.sum(axis=1, keepdims=True)

    ambient = np.array([0.55, 0.20, 0.15, 0.10]) @ prof
    ambient = ambient / ambient.sum()

    rows_X, rows_native, obs_rows = [], [], []
    for smp in ("S1", "S2"):
        for k, ct in enumerate(lineages):
            for i in range(200):
                rho = float(rhos[i % len(rhos)])
                lib = float(rng.lognormal(np.log(2800.0), 0.22))
                c_nat = rng.poisson(max(1.0 - rho, 0.0) * lib * prof[k])
                c_soup = rng.poisson(rho * lib * ambient) if rho > 0 else np.zeros(n_genes, dtype=np.int64)
                rows_native.append(c_nat)
                rows_X.append(c_nat + c_soup)
                obs_rows.append({"sample": smp, "condition": "IR" if smp == "S2" else "Sham",
                                 "true_cell_type": ct, "true_rho": rho})

    obs = pd.DataFrame(obs_rows, index=[f"cell{i:05d}" for i in range(len(obs_rows))])
    a = ad.AnnData(X=sparse.csr_matrix(np.asarray(rows_X, dtype=np.float32)), obs=obs, var=pd.DataFrame(index=genes))
    a.layers["true_native"] = sparse.csr_matrix(np.asarray(rows_native, dtype=np.float32))

    bg_rows, bg_batch = [], []
    for smp in ("S1", "S2"):
        for _ in range(1000):
            bg_rows.append(rng.poisson(float(rng.uniform(40.0, 120.0)) * ambient))
            bg_batch.append(smp)
    bg_mat = sparse.csr_matrix(np.asarray(bg_rows, dtype=np.float32))
    marker_idx = {ct: np.arange(k * n_markers, (k + 1) * n_markers) for k, ct in enumerate(lineages)}
    return a, bg_mat, bg_batch, marker_idx


def _decontx_marker_metrics(a_decont, marker_idx: dict[str, np.ndarray]) -> tuple[float, float]:
    X_raw = a_decont.layers["raw_counts"].toarray()
    X_dec = a_decont.layers["counts"].toarray()
    ct_arr = a_decont.obs["true_cell_type"].astype(str).to_numpy()
    raw_off = dec_off = raw_nat = dec_nat = 0.0
    for ct, gidx in marker_idx.items():
        m_nat = ct_arr == ct
        m_off = ~m_nat
        raw_nat += float(X_raw[np.ix_(m_nat, gidx)].sum())
        dec_nat += float(X_dec[np.ix_(m_nat, gidx)].sum())
        raw_off += float(X_raw[np.ix_(m_off, gidx)].sum())
        dec_off += float(X_dec[np.ix_(m_off, gidx)].sum())
    fp_red = 1.0 - (dec_off / max(raw_off, 1.0)) if raw_off > 0 else 1.0
    nat_pres = dec_nat / max(raw_nat, 1.0)
    return float(fp_red), float(nat_pres)


@case("sc_decontx_planted_soup", packages=("anndata", "scipy"))
def sc_decontx_planted_soup(params, workdir, cache):
    """4-lineage synthetic scRNA with planted ambient soup rho in {0.05, 0.15, 0.25} + matched empty droplets."""
    a, bg_mat, bg_batch, marker_idx = _make_decontx_toy([0.05, 0.15, 0.25], seed=11)
    out = _run("ambient_decontx", a.copy(), workdir, **{**params, "background_matrix": bg_mat, "background_batch": bg_batch})
    true_rho = out.obs["true_rho"].to_numpy(float)
    est_rho = out.obs["decontX_contamination"].to_numpy(float)
    fp_red, nat_pres = _decontx_marker_metrics(out, marker_idx)
    return {
        "rho_mae": float(np.mean(np.abs(est_rho - true_rho))),
        "rho_pearson_r": float(np.corrcoef(true_rho, est_rho)[0, 1]),
        "non_expressing_fp_reduction": fp_red,
        "native_marker_preservation": nat_pres,
    }


@case("sc_decontx_clean_null", packages=("scanpy", "anndata", "scipy"))
def sc_decontx_clean_null(params, workdir, cache):
    """Zero-soup null (rho=0) must preserve native markers; log1p input must be refused."""
    import scanpy as sc

    a, _, _, marker_idx = _make_decontx_toy([0.0], seed=17)
    out = _run("ambient_decontx", a.copy(), workdir, **params)
    est_rho = out.obs["decontX_contamination"].to_numpy(float)
    _, nat_pres = _decontx_marker_metrics(out, marker_idx)
    a_log = a.copy()
    sc.pp.normalize_total(a_log, target_sum=1e4)
    sc.pp.log1p(a_log)
    a_log.layers.clear()
    refused = 0.0
    try:
        _run("ambient_decontx", a_log, workdir, **params)
    except ValueError as err:
        if "integer" in str(err).lower():
            refused = 1.0
    return {
        "median_estimated_rho": float(np.median(est_rho)),
        "native_marker_preservation": nat_pres,
        "non_integer_refused": refused,
    }


@case("sc_decontx_p1_asymmetric_source_trap", packages=("anndata", "scipy"))
def sc_decontx_p1_asymmetric_source_trap(params, workdir, cache):
    """Asymmetric source-cluster trap (300 vs 5 Hepatocytes across Sham/IR): prevents differential stripping."""
    import anndata as ad
    from scipy import sparse

    rng = np.random.default_rng(77)
    lineages = ["Hepatocyte", "B_cell", "T_cell", "Myeloid"]
    n_m, n_bg = 20, 300
    genes = [f"{ct}_M{j:02d}" for ct in lineages for j in range(n_m)] + [f"BG{j:03d}" for j in range(n_bg)]
    bg_r = rng.gamma(0.8, 0.8, n_bg)
    prof = np.zeros((4, len(genes)), dtype=np.float64)
    for k in range(4):
        prof[k, 4 * n_m :] = bg_r
        prof[k, k * n_m : (k + 1) * n_m] = rng.uniform(25.0, 50.0, n_m)
    prof = prof / prof.sum(axis=1, keepdims=True)
    amb = 0.60 * prof[0] + 0.15 * prof[1] + 0.15 * prof[2] + 0.10 * prof[3]
    amb = amb / amb.sum()

    rows, obs = [], []
    for smp, n_hep in [("Sham", 300), ("IR", 5)]:
        for k, ct in enumerate(lineages):
            for _ in range({"Hepatocyte": n_hep, "B_cell": 300, "T_cell": 300, "Myeloid": 300}[ct]):
                lib = float(rng.lognormal(np.log(2500.0), 0.20))
                rows.append(rng.poisson(0.92 * lib * prof[k]) + rng.poisson(0.08 * lib * amb))
                obs.append({"sample": smp, "condition": smp, "true_cell_type": ct})
    a = ad.AnnData(
        sparse.csr_matrix(np.asarray(rows, dtype=np.float32)),
        obs=pd.DataFrame(obs, index=[f"p1c{i:04d}" for i in range(len(obs))]),
        var=pd.DataFrame(index=genes),
    )
    out = _run("ambient_decontx", a.copy(), workdir, **params)
    Xr, Xd = out.layers["raw_counts"].toarray(), out.layers["counts"].toarray()
    ct, smp = out.obs["true_cell_type"].to_numpy(), out.obs["sample"].to_numpy()
    b_sh, b_ir = (ct == "B_cell") & (smp == "Sham"), (ct == "B_cell") & (smp == "IR")
    hep_g = np.arange(0, n_m)
    raw_sh, raw_ir = Xr[np.ix_(b_sh, hep_g)].sum(axis=0), Xr[np.ix_(b_ir, hep_g)].sum(axis=0)
    dec_sh, dec_ir = Xd[np.ix_(b_sh, hep_g)].sum(axis=0), Xd[np.ix_(b_ir, hep_g)].sum(axis=0)
    shift = np.abs(np.log2((dec_ir + 1.0) / (dec_sh + 1.0)) - np.log2((raw_ir + 1.0) / (raw_sh + 1.0)))
    rem_sh = 1.0 - dec_sh.sum() / max(raw_sh.sum(), 1.0)
    rem_ir = 1.0 - dec_ir.sum() / max(raw_ir.sum(), 1.0)
    ratio = float(rem_ir / max(rem_sh, 1e-6))
    return {
        "max_abs_decont_shift": float(np.max(shift)),
        "removal_ratio_ir_vs_sham_min": ratio,
        "removal_ratio_ir_vs_sham_max": ratio,
    }


@case("public_hgmm_decontx_groundtruth", packages=("scanpy", "anndata", "scipy"))
def public_hgmm_decontx_groundtruth(params, workdir, cache):
    """Official 10x hgmm_1k_v3 human+mouse mixture (Yang 2020 Fig 2 ground truth, unsupervised z=NULL)."""
    p_tar = _fetch_public_bench(
        "hgmm_1k_v3_filtered_feature_bc_matrix.tar.gz",
        "https://cf.10xgenomics.com/samples/cell-exp/3.0.0/hgmm_1k_v3/hgmm_1k_v3_filtered_feature_bc_matrix.tar.gz",
        "3dffdda7376fe88bfdf61d0b8674a8f948c923f8befe131d86849f79957e5b6c",
    )
    a = _read_10x_tar_bench(p_tar, var_names="gene_ids")
    is_hg = a.var_names.str.startswith("hg19_")
    is_mm = a.var_names.str.startswith("mm10_")
    hg_tot = np.asarray(a[:, is_hg].X.sum(axis=1)).ravel().astype(np.float64)
    mm_tot = np.asarray(a[:, is_mm].X.sum(axis=1)).ravel().astype(np.float64)
    cross_frac = np.minimum(hg_tot, mm_tot) / np.maximum(hg_tot + mm_tot, 1.0)
    singlets = cross_frac < 0.20
    a_s = a[singlets].copy()
    true_cross = cross_frac[singlets]
    is_hg_cell = hg_tot[singlets] > mm_tot[singlets]

    out = _run("ambient_decontx", a_s, workdir, **params)
    est = out.obs["decontX_contamination"].to_numpy(float)
    Xr, Xd = out.layers["raw_counts"].tocsr(), out.layers["counts"].tocsr()
    raw_cross = float(Xr[is_hg_cell][:, is_mm].sum() + Xr[~is_hg_cell][:, is_hg].sum())
    dec_cross = float(Xd[is_hg_cell][:, is_mm].sum() + Xd[~is_hg_cell][:, is_hg].sum())
    raw_nat = float(Xr[is_hg_cell][:, is_hg].sum() + Xr[~is_hg_cell][:, is_mm].sum())
    dec_nat = float(Xd[is_hg_cell][:, is_hg].sum() + Xd[~is_hg_cell][:, is_mm].sum())
    return {
        "cross_species_rho_pearson_r": float(np.corrcoef(true_cross, est)[0, 1]),
        "cross_species_read_reduction": float(1.0 - dec_cross / max(raw_cross, 1.0)),
        "native_species_retention": float(dec_nat / max(raw_nat, 1.0)),
    }


@case("public_pbmc4k_decontx", packages=("scanpy", "igraph", "sklearn", "scipy"))
def public_pbmc4k_decontx(params, workdir, cache):
    """Official 10x PBMC 4k raw+filtered matrices (Yang et al. 2020 standard)."""
    import scanpy as sc
    from sklearn.metrics import adjusted_rand_score

    a_raw, a_flt = _pbmc4k_pair(cache)
    a = a_flt.copy()
    sc.pp.filter_cells(a, min_genes=200)
    tmp = a.copy()
    sc.pp.normalize_total(tmp, target_sum=1e4)
    sc.pp.log1p(tmp)
    sc.pp.highly_variable_genes(tmp, n_top_genes=2000)
    sc.pp.pca(tmp, n_comps=20, mask_var="highly_variable", random_state=0)
    sc.pp.neighbors(tmp, n_neighbors=15, n_pcs=20, random_state=0)
    sc.tl.leiden(tmp, resolution=0.5, random_state=0, key_added="raw_leiden")
    canon = {
        "T": ["CD3D", "CD3E", "TRAC", "IL7R"],
        "B": ["CD79A", "CD79B", "MS4A1"],
        "Monocyte": ["LYZ", "S100A8", "S100A9", "FCN1", "CST3"],
        "NK": ["GNLY", "NKG7", "PRF1"],
    }
    for k, gs in canon.items():
        sc.tl.score_genes(tmp, [g for g in gs if g in tmp.var_names], score_name=f"sc_{k}", random_state=0)
    cl_map = {
        cl: max(canon, key=lambda k: float(tmp.obs.loc[tmp.obs["raw_leiden"] == cl, f"sc_{k}"].mean()))
        for cl in tmp.obs["raw_leiden"].unique()
    }
    a.obs["raw_leiden"] = tmp.obs["raw_leiden"].astype(str).to_numpy()
    a.obs["coarse_lineage"] = tmp.obs["raw_leiden"].map(cl_map).astype(str).to_numpy()

    raw_tot = np.asarray(a_raw.X.sum(axis=1)).ravel()
    bg_idx = np.flatnonzero((raw_tot >= 50) & (raw_tot <= 100))
    if len(bg_idx) > 10000:
        bg_idx = np.sort(np.random.default_rng(0).choice(bg_idx, 10000, replace=False))
    a_bg = a_raw[bg_idx, a.var_names].X.tocsr()

    out = _run("ambient_decontx", a.copy(), workdir, **{**params, "background_matrix": a_bg})
    Xr, Xd = out.layers["raw_counts"].tocsr(), out.layers["counts"].tocsr()
    lin, vn = out.obs["coarse_lineage"].to_numpy(), out.var_names

    def _pair_sum(genes, mask):
        idx = [vn.get_loc(g) for g in genes if g in vn]
        return float(Xr[mask][:, idx].sum()), float(Xd[mask][:, idx].sum())

    drops = [
        1.0 - d / max(r, 1.0)
        for r, d in [
            _pair_sum(["LYZ", "S100A8", "S100A9"], np.isin(lin, ["T", "B"])),
            _pair_sum(["CD79A", "MS4A1"], np.isin(lin, ["T", "Monocyte"])),
            _pair_sum(["CD3D", "CD3E"], np.isin(lin, ["B", "Monocyte"])),
        ]
    ]
    rets = [
        d / max(r, 1.0)
        for r, d in [
            _pair_sum(["LYZ", "S100A8", "S100A9"], lin == "Monocyte"),
            _pair_sum(["CD79A", "MS4A1"], lin == "B"),
            _pair_sum(["CD3D", "CD3E"], lin == "T"),
        ]
    ]
    t2 = out.copy()
    t2.X = t2.layers["counts"].copy()
    sc.pp.normalize_total(t2, target_sum=1e4)
    sc.pp.log1p(t2)
    sc.pp.highly_variable_genes(t2, n_top_genes=2000)
    sc.pp.pca(t2, n_comps=20, mask_var="highly_variable", random_state=0)
    sc.pp.neighbors(t2, n_neighbors=15, n_pcs=20, random_state=0)
    sc.tl.leiden(t2, resolution=0.5, random_state=0, key_added="dec_leiden")
    return {
        "cross_lineage_soup_drop": float(np.mean(drops)),
        "native_marker_retention": float(np.mean(rets)),
        "cluster_ari": float(adjusted_rand_score(out.obs["raw_leiden"], t2.obs["dec_leiden"])),
    }


def _make_scdblfinder_toy(doublet_rate: float, cells_per_sample: int = 1000, n_samples: int = 2, seed: int = 21):
    import anndata as ad
    from scipy import sparse

    rng = np.random.default_rng(seed)
    types = ["Hepatocyte", "Kupffer", "LSEC", "Stellate", "Neutrophil"]
    props = np.array([0.30, 0.20, 0.20, 0.15, 0.15])
    n_markers, n_bg = 35, 625
    n_genes = len(types) * n_markers + n_bg
    genes = [f"{ct}_M{j:02d}" for ct in types for j in range(n_markers)] + [f"Gene{j:04d}" for j in range(n_bg)]
    base = rng.gamma(0.5, 0.7, n_genes)
    prof = np.tile(base, (len(types), 1))
    for k in range(len(types)):
        prof[k, k * n_markers : (k + 1) * n_markers] += rng.uniform(8.0, 24.0, n_markers)

    X_rows, obs_rows = [], []
    for s_i in range(n_samples):
        smp = f"S{s_i + 1}"
        seff = np.exp(rng.normal(0.0, 0.10, n_genes))
        ct_idx = rng.choice(len(types), size=cells_per_sample, p=props)
        s_X = np.asarray([rng.poisson(prof[ci] * seff * rng.lognormal(0.0, 0.25)) for ci in ct_idx], dtype=np.float32)
        for i, ci in enumerate(ct_idx):
            X_rows.append(s_X[i])
            obs_rows.append({"sample": smp, "true_cell_type": types[ci], "is_doublet": False})
        if doublet_rate > 0:
            n_dbl = int(round(cells_per_sample * doublet_rate / (1.0 - doublet_rate)))
            for _ in range(n_dbl):
                i = int(rng.integers(0, cells_per_sample))
                j = int(rng.choice(np.flatnonzero(ct_idx != ct_idx[i])))
                X_rows.append(s_X[i] + s_X[j])
                obs_rows.append({"sample": smp, "true_cell_type": f"{types[ct_idx[i]]}+{types[ct_idx[j]]}", "is_doublet": True})
    obs = pd.DataFrame(obs_rows, index=[f"bc{i:05d}" for i in range(len(obs_rows))])
    return ad.AnnData(X=sparse.csr_matrix(np.asarray(X_rows, dtype=np.float32)), obs=obs, var=pd.DataFrame(index=genes))


@case("sc_scdblfinder_planted_3pct_8pct", packages=("scanpy", "sklearn", "skimage"))
def sc_scdblfinder_planted_3pct_8pct(params, workdir, cache):
    """Planted heterotypic doublets at 3% (3.5k lane) and 8% (8k lane); compares AUROC/AUPRC/F1 vs Scrublet."""
    import scanpy as sc
    from sklearn.metrics import average_precision_score, f1_score, roc_auc_score

    res, wins = {}, []
    for rate, tag, n_cells, seed in [(0.03, "3pct", 3500, 21), (0.08, "8pct", 8000, 22)]:
        a = _make_scdblfinder_toy(rate, cells_per_sample=n_cells, n_samples=1, seed=seed)
        y = a.obs["is_doublet"].to_numpy(bool)
        out = _run("doublet_scdblfinder", a.copy(), workdir, **{**params, "remove": False})
        s_sdf, p_sdf = out.obs["doublet_score"].to_numpy(float), out.obs["predicted_doublet"].to_numpy(bool)
        b = a.copy()
        sc.pp.scrublet(b, expected_doublet_rate=0.06, random_state=0)
        auroc_sdf = float(roc_auc_score(y, s_sdf))
        auroc_scr = float(roc_auc_score(y, b.obs["doublet_score"].to_numpy(float)))
        res[f"auroc_{tag}"] = auroc_sdf
        res[f"auprc_{tag}"] = float(average_precision_score(y, s_sdf))
        res[f"f1_{tag}"] = float(f1_score(y, p_sdf, zero_division=0))
        wins.append(auroc_sdf >= auroc_scr)
    res["beats_or_matches_scrublet_auroc"] = float(all(wins))
    return res


@case("sc_scdblfinder_singlets_null", packages=("scanpy", "anndata", "scipy"))
def sc_scdblfinder_singlets_null(params, workdir, cache):
    """Pure singlets (0% doublets) must keep FPR <= 0.02; log1p input must be refused."""
    import scanpy as sc

    a = _make_scdblfinder_toy(0.0, cells_per_sample=1000, n_samples=2, seed=29)
    out = _run("doublet_scdblfinder", a.copy(), workdir, **{**params, "remove": False})
    a_log = a.copy()
    sc.pp.normalize_total(a_log, target_sum=1e4)
    sc.pp.log1p(a_log)
    refused = 0.0
    try:
        _run("doublet_scdblfinder", a_log, workdir, **{**params, "remove": False})
    except ValueError as err:
        if "integer" in str(err).lower():
            refused = 1.0
    return {"false_positive_rate": float(out.obs["predicted_doublet"].mean()), "non_integer_refused": refused}


@case("public_hto_pbmc_doublets", packages=("scanpy", "sklearn", "skimage", "scipy"))
def public_hto_pbmc_doublets(params, workdir, cache):
    """Real experimental Cell Hashing / HTO ground-truth PBMC benchmark (Stoeckius 2018 GSE108313)."""
    import gzip
    import shutil
    import subprocess
    import tempfile
    import anndata as ad
    import scanpy as sc
    from scipy import sparse
    from sklearn.metrics import average_precision_score, f1_score, roc_auc_score

    p_rna = _fetch_public_bench(
        "GSM2895282_Hashtag-RNA.umi.txt.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2895nnn/GSM2895282/suppl/GSM2895282_Hashtag-RNA.umi.txt.gz",
        "98a2be289ce79c2a2104eeaff3e39528ea25dfa0b3f3c1faf7246843f65ce3d9",
    )
    p_hto = _fetch_public_bench(
        "GSM2895283_Hashtag-HTO-count.csv.gz",
        "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2895nnn/GSM2895283/suppl/GSM2895283_Hashtag-HTO-count.csv.gz",
        "68ab6cd853964026a79f5c3da58a901808eab18c25684b3eecd41ebb71b9bce2",
    )
    hto_df = pd.read_csv(p_hto, index_col=0)
    hto_mat = hto_df.loc[[i for i in hto_df.index if str(i).startswith("Batch")]]
    hto_pass = set(hto_mat.columns[hto_mat.sum(axis=0) >= 50].astype(str))

    with gzip.open(p_rna, "rt") as f:
        bcs_all = f.readline().rstrip("\r\n").split("\t")[1:]
    colmap = np.full(len(bcs_all), -1, dtype=np.int32)
    kept_bcs = []
    for j, bc in enumerate(bcs_all):
        if bc in hto_pass:
            colmap[j] = len(kept_bcs)
            kept_bcs.append(bc)
    gcc = shutil.which("gcc")
    if not gcc:
        raise RuntimeError("gcc required for fast sparse HTO TSV parsing")
    with tempfile.TemporaryDirectory(prefix="bioflow_hto_") as td:
        td_p = Path(td)
        (td_p / "reader.c").write_text(_QC4_C_SPARSE_TSV, encoding="utf-8")
        subprocess.run([gcc, "-O3", str(td_p / "reader.c"), "-o", str(td_p / "reader")], check=True)
        with (td_p / "colmap.bin").open("wb") as f:
            np.array([len(colmap)], dtype=np.int32).tofile(f)
            colmap.tofile(f)
        p_gz = subprocess.Popen(["gzip", "-dc", str(p_rna)], stdout=subprocess.PIPE)
        p_rd = subprocess.Popen([str(td_p / "reader"), str(td_p / "colmap.bin"), str(td_p / "genes.txt"), str(td_p / "trips.bin")], stdin=p_gz.stdout)
        p_gz.stdout.close()
        assert p_rd.wait() == 0 and p_gz.wait() == 0
        genes = [g for g in (td_p / "genes.txt").read_text(encoding="utf-8").splitlines() if g]
        trips = np.fromfile(td_p / "trips.bin", dtype=np.int32).reshape(-1, 3)
        X_rna = sparse.coo_matrix((trips[:, 2].astype(np.float32), (trips[:, 1], trips[:, 0])), shape=(len(kept_bcs), len(genes))).tocsr()

        tot_umi = np.asarray(X_rna.sum(axis=1)).ravel()
        n_genes = np.asarray((X_rna > 0).sum(axis=1)).ravel()
        keep = (n_genes >= 200) & (tot_umi >= 500)
        bcs_keep = pd.Index(kept_bcs)[keep]
        hto_keep = hto_mat[bcs_keep]
        hto_keep.to_csv(td_p / "hto.csv")
        r_hd = (
            'suppressPackageStartupMessages(library(DropletUtils)); a <- commandArgs(TRUE); '
            'h <- as.matrix(read.csv(a[1], row.names=1, check.names=FALSE)); r <- DropletUtils::hashedDrops(h); '
            'write.csv(data.frame(barcode=rownames(r), doublet=as.logical(r$Doublet), confident=as.logical(r$Confident)), a[2], row.names=FALSE)'
        )
        subprocess.run(["Rscript", "--vanilla", "-e", r_hd, str(td_p / "hto.csv"), str(td_p / "hd.csv")], check=True)
        hd = pd.read_csv(td_p / "hd.csv").set_index("barcode").reindex(bcs_keep)

    hd_dbl = hd["doublet"].fillna(False).to_numpy(bool)
    hd_sng = hd["confident"].fillna(False).to_numpy(bool) & (~hd_dbl)
    eval_m = hd_dbl | hd_sng
    a = ad.AnnData(
        X=X_rna[keep][eval_m].tocsr(),
        obs=pd.DataFrame({"sample": "PBMC_HTO_GSE108313", "hto_doublet": hd_dbl[eval_m]}, index=bcs_keep[eval_m].astype(str)),
        var=pd.DataFrame(index=pd.Index(genes, dtype=str)),
    )
    y = a.obs["hto_doublet"].to_numpy(bool)
    out = _run("doublet_scdblfinder", a.copy(), workdir, **{**params, "remove": False})
    s_sdf, p_sdf = out.obs["doublet_score"].to_numpy(float), out.obs["predicted_doublet"].to_numpy(bool)
    b = a.copy()
    sc.pp.scrublet(b, expected_doublet_rate=0.06, random_state=0)
    auroc_sdf = float(roc_auc_score(y, s_sdf))
    auroc_scr = float(roc_auc_score(y, b.obs["doublet_score"].to_numpy(float)))
    return {
        "auroc": auroc_sdf,
        "auprc": float(average_precision_score(y, s_sdf)),
        "f1": float(f1_score(y, p_sdf, zero_division=0)),
        "auroc_delta_vs_scrublet": float(auroc_sdf - auroc_scr),
    }


def _make_emptydrops_liver_toy(high_plateau: bool = False, seed: int = 31):
    import anndata as ad
    from scipy import sparse

    rng = np.random.default_rng(seed)
    n_genes = 600
    genes = ["Alb"] + [f"Hep{i:02d}" for i in range(49)] + [f"Tcell{i:02d}" for i in range(40)] + [f"Neut{i:02d}" for i in range(40)] + [f"BG{i:03d}" for i in range(n_genes - 130)]
    bg = rng.gamma(0.6, 0.7, n_genes)
    p_hep = bg.copy(); p_hep[1:50] += rng.uniform(15.0, 40.0, 49); p_hep = p_hep / p_hep.sum(); p_hep[0] = 0.08; p_hep /= p_hep.sum()
    p_t = bg.copy() * 0.5; p_t[0] = 0.0; p_t[50:90] += rng.uniform(20.0, 45.0, 40); p_t /= p_t.sum()
    p_n = bg.copy() * 0.5; p_n[0] = 0.0; p_n[90:130] += rng.uniform(20.0, 45.0, 40); p_n /= p_n.sum()
    ambient = 0.75 * p_hep + 0.15 * p_t + 0.10 * p_n; ambient[0] = 0.0; ambient = ambient / ambient.sum() * 0.95; ambient[0] = 0.05

    X_rows, bc_types = [], []
    for _ in range(300):
        lib = float(rng.uniform(6000.0, 12000.0) if high_plateau else rng.lognormal(np.log(8000.0), 0.25))
        X_rows.append(rng.poisson(lib * ((0.95 if high_plateau else 0.97) * p_hep + (0.05 if high_plateau else 0.03) * ambient)))
        bc_types.append("large_parenchymal")
    for ct_p in (p_t, p_n):
        for _ in range(150):
            lib = float(rng.uniform(900.0, 1800.0) if high_plateau else np.clip(rng.lognormal(np.log(650.0), 0.25), 350.0, 1400.0))
            X_rows.append(rng.poisson(lib * ((0.90 if high_plateau else 0.95) * ct_p + (0.10 if high_plateau else 0.05) * ambient)))
            bc_types.append("small_immune")
    if high_plateau:
        for _ in range(4000):
            X_rows.append(rng.poisson(float(rng.uniform(300.0, 500.0)) * ambient)); bc_types.append("empty")
        for _ in range(1000):
            X_rows.append(rng.poisson(float(rng.uniform(50.0, 300.0)) * ambient)); bc_types.append("empty")
    else:
        for _ in range(5000):
            lib = float(rng.choice([rng.uniform(15.0, 95.0), rng.uniform(95.0, 240.0)], p=[0.75, 0.25]))
            X_rows.append(rng.poisson(lib * ambient)); bc_types.append("empty")
    obs = pd.DataFrame({"sample": "LiverRaw", "true_droplet_type": bc_types}, index=[f"bc{i:05d}" for i in range(len(bc_types))])
    return ad.AnnData(X=sparse.csr_matrix(np.asarray(X_rows, dtype=np.float32)), obs=obs, var=pd.DataFrame(index=genes))


@case("sc_emptydrops_bimodal_small_immune", packages=("anndata", "scipy"))
def sc_emptydrops_bimodal_small_immune(params, workdir, cache):
    """Bimodal liver raw droplet pool (large hepatocytes + small immune + 5% Alb empty droplets)."""
    a = _make_emptydrops_liver_toy(high_plateau=False, seed=31)
    out = _run("cell_calling_emptydrops", a.copy(), workdir, **{**params, "filter_cells": False})
    dt = out.obs["true_droplet_type"].to_numpy()
    called = out.obs["emptydrops_is_cell"].to_numpy(bool)
    tot = out.obs["emptydrops_total"].to_numpy(float)
    small_rec = float(called[dt == "small_immune"].mean())
    umi2000_small = float((tot >= 2000)[dt == "small_immune"].mean())
    return {
        "small_cell_recall": small_rec,
        "large_cell_recall": float(called[dt == "large_parenchymal"].mean()),
        "empty_droplet_fdr": float((called & (dt == "empty")).sum() / max(int(called.sum()), 1)),
        "small_cell_recall_gain_vs_umi2000": float(small_rec - umi2000_small),
    }


@case("sc_emptydrops_pure_empty_null", packages=("anndata", "scipy"))
def sc_emptydrops_pure_empty_null(params, workdir, cache):
    """Pure empty-droplet pool must keep FPR <= 0.01; pre-filtered matrices must be refused."""
    import anndata as ad
    from scipy import sparse

    rng = np.random.default_rng(37)
    ambient = rng.gamma(0.5, 1.0, 500); ambient /= ambient.sum()
    libs = rng.lognormal(np.log(70.0), 0.45, size=5000).clip(15.0, 320.0)
    a_empty = ad.AnnData(
        X=sparse.csr_matrix(np.asarray([rng.poisson(l * ambient) for l in libs], dtype=np.float32)),
        obs=pd.DataFrame({"sample": "PureEmpty"}, index=[f"e{i:05d}" for i in range(5000)]),
        var=pd.DataFrame(index=[f"G{i:04d}" for i in range(500)]),
    )
    out = _run("cell_calling_emptydrops", a_empty, workdir, **{**params, "filter_cells": False})
    a_bim = _make_emptydrops_liver_toy(high_plateau=False, seed=31)
    a_flt = a_bim[np.asarray(a_bim.X.sum(axis=1)).ravel() >= 500].copy()
    refused = 0.0
    try:
        _run("cell_calling_emptydrops", a_flt, workdir, **{**params, "filter_cells": False})
    except ValueError as err:
        if "filtered" in str(err).lower() or "empty" in str(err).lower():
            refused = 1.0
    return {"empty_pool_fpr": float(out.obs["emptydrops_is_cell"].mean()), "filtered_matrix_refused": refused}


@case("sc_emptydrops_high_ambient_plateau_trap", packages=("anndata", "scipy"))
def sc_emptydrops_high_ambient_plateau_trap(params, workdir, cache):
    """High-ambient 300-500 UMI empty plateau (GSE349785/C4-like); verifies lower=500 & knee protection."""
    a = _make_emptydrops_liver_toy(high_plateau=True, seed=39)
    out = _run("cell_calling_emptydrops", a.copy(), workdir, **{**params, "filter_cells": False})
    dt = out.obs["true_droplet_type"].to_numpy()
    called = out.obs["emptydrops_is_cell"].to_numpy(bool)
    meta = out.uns["cell_calling_emptydrops"]["sample_summary"].iloc[0]
    knee, ret = float(meta["knee"]), float(meta["retain_used"])
    return {
        "plateau_empty_fdr": float((called & (dt == "empty")).sum() / max(int(called.sum()), 1)),
        "small_cell_recall": float(called[dt == "small_immune"].mean()),
        "large_cell_recall": float(called[dt == "large_parenchymal"].mean()),
        "knee_above_plateau": float(np.isfinite(knee) and knee > 500.0 and np.isfinite(ret) and abs(ret - knee) < 1.0),
    }


@case("public_pbmc4k_emptydrops", packages=("scanpy", "anndata", "scipy"))
def public_pbmc4k_emptydrops(params, workdir, cache):
    """Official 10x PBMC 4k raw unfiltered matrix (Lun et al. 2019 standard)."""
    a_raw, _ = _pbmc4k_pair(cache)
    out = _run("cell_calling_emptydrops", a_raw.copy(), workdir, **{**params, "filter_cells": False})
    called = out.obs["emptydrops_is_cell"].to_numpy(bool)
    tot = out.obs["emptydrops_total"].to_numpy(float)
    knee = float(out.uns["cell_calling_emptydrops"]["sample_summary"].iloc[0]["knee"])
    rescued = called & (tot < knee)
    rejected = (~called) & (tot > float(params.get("lower", 100))) & (tot < knee)
    gidx = [out.var_names.get_loc(g) for g in ["PPBP", "PF4", "GP9", "CD3D", "CD3E", "NKG7", "GNLY", "CD79A", "MS4A1", "CST3"] if g in out.var_names]
    X_csr = out.X.tocsr()
    cp_res = float(np.mean(np.asarray(X_csr[rescued][:, gidx].sum(axis=1)).ravel() / np.maximum(tot[rescued], 1.0) * 1e4)) if rescued.any() else 0.0
    cp_rej = float(np.mean(np.asarray(X_csr[rejected][:, gidx].sum(axis=1)).ravel() / np.maximum(tot[rejected], 1.0) * 1e4)) if rejected.any() else 1e-6
    return {
        "n_called_cells": float(called.sum()),
        "low_umi_cells_recovered_vs_knee": float(rescued.sum()),
        "recovered_immune_platelet_enrichment": float(cp_res / max(cp_rej, 1e-6)),
        "empty_droplet_rejection_rate": float(1.0 - called.mean()),
    }


def _deconv_score_metrics(W_true: np.ndarray, W_est: np.ndarray) -> dict:
    from scipy.spatial.distance import jensenshannon

    r = float(np.corrcoef(W_true.ravel(), W_est.ravel())[0, 1])
    rmse = float(np.sqrt(np.mean((W_true - W_est) ** 2)))
    jsds = [float(jensenshannon(p / max(p.sum(), 1e-12), q / max(q.sum(), 1e-12), base=2.0) ** 2) for p, q in zip(W_true, W_est)]
    return {"pearson_r": r, "rmse": rmse, "mean_jsd": float(np.nanmean(jsds))}


def _make_rctd_toy(absent_last: bool = False, seed: int = 41):
    import anndata as ad
    from scipy import sparse

    rng = np.random.default_rng(seed)
    types = ["Hepatocyte", "LSEC", "Kupffer", "HSC", "Neutrophil"]
    n_markers, n_bg = 35, 425
    n_genes = len(types) * n_markers + n_bg
    genes = [f"{ct}_M{j:02d}" for ct in types for j in range(n_markers)] + [f"Gene{j:04d}" for j in range(n_bg)]
    base = rng.gamma(0.6, 0.8, n_genes)
    prof = np.tile(base, (len(types), 1))
    for k in range(len(types)):
        prof[k, k * n_markers : (k + 1) * n_markers] += rng.uniform(12.0, 40.0, n_markers)

    ref_X, ref_ct = [], []
    for k, ct in enumerate(types):
        for _ in range(80):
            ref_X.append(rng.poisson(prof[k] * rng.lognormal(np.log(2.5), 0.25)))
            ref_ct.append(ct)
    ref = ad.AnnData(sparse.csr_matrix(np.asarray(ref_X, dtype=np.float32)),
                     obs=pd.DataFrame({"cell_type": ref_ct}, index=[f"rc{i:04d}" for i in range(len(ref_ct))]),
                     var=pd.DataFrame(index=genes))

    gamma = np.clip(np.exp(rng.normal(0.0, 0.7, n_genes)), 0.25, 4.0)
    prof_sp = (prof / prof.sum(axis=1, keepdims=True)) * gamma[None, :]
    prof_sp /= prof_sp.sum(axis=1, keepdims=True)
    n_spots = 180
    W_true = np.column_stack([rng.dirichlet([3.0, 1.5, 1.2, 0.8], size=n_spots), np.zeros(n_spots)]) if absent_last else rng.dirichlet([3.0, 1.5, 1.0, 0.8, 1.0], size=n_spots)
    sp_X = np.asarray([rng.poisson((W_true[i] @ prof_sp) * rng.uniform(4000, 12000)) for i in range(n_spots)], dtype=np.float32)
    vis = ad.AnnData(sparse.csr_matrix(sp_X), obs=pd.DataFrame({"sample": "SimVisium"}, index=[f"sp{i:04d}" for i in range(n_spots)]), var=pd.DataFrame(index=genes))
    vis.obsm["spatial"] = np.column_stack([(np.arange(n_spots) % 15).astype(float), (np.arange(n_spots) // 15).astype(float)])
    return vis, ref, types, W_true


@case("spatial_rctd_planted_cross_platform", packages=("anndata", "scipy"))
def spatial_rctd_planted_cross_platform(params, workdir, cache):
    """Synthetic Visium spots with Dirichlet truth + cross-platform gene-specific shift."""
    vis, ref, types, W_true = _make_rctd_toy(absent_last=False, seed=41)
    out = _run("rctd_deconvolution", vis.copy(), workdir, **{"reference": ref, **params})
    return _deconv_score_metrics(W_true, out.obsm["cell_fractions"][types].to_numpy(float))


@case("spatial_rctd_absent_type_and_log1p_trap", packages=("scanpy", "anndata", "scipy"))
def spatial_rctd_absent_type_and_log1p_trap(params, workdir, cache):
    """Absent type leakage <= 0.03, linear/RCTD beats naive log1p NNLS, and log1p input refused."""
    import scanpy as sc
    from scipy import optimize, sparse

    vis_abs, ref_abs, types, _ = _make_rctd_toy(absent_last=True, seed=43)
    out_abs = _run("rctd_deconvolution", vis_abs.copy(), workdir, **{"reference": ref_abs, **params})
    leak = float(out_abs.obsm["cell_fractions"]["Neutrophil"].mean())

    vis_p, ref_p, types_p, W_p = _make_rctd_toy(absent_last=False, seed=41)
    out_lin = _run("rctd_deconvolution", vis_p.copy(), workdir, **{"reference": ref_p, **params})
    rmse_lin = _deconv_score_metrics(W_p, out_lin.obsm["cell_fractions"][types_p].to_numpy(float))["rmse"]

    Xr = ref_p.X.toarray() if sparse.issparse(ref_p.X) else np.asarray(ref_p.X, dtype=np.float64)
    Xr = np.log1p(Xr / np.maximum(Xr.sum(axis=1, keepdims=True), 1.0) * 1e4)
    lab = ref_p.obs["cell_type"].astype(str).to_numpy()
    S = np.column_stack([Xr[lab == t].mean(axis=0) for t in types_p])
    Xs = vis_p.X.toarray() if sparse.issparse(vis_p.X) else np.asarray(vis_p.X, dtype=np.float64)
    Xs = np.log1p(Xs / np.maximum(Xs.sum(axis=1, keepdims=True), 1.0) * 1e4)
    W_log = np.zeros((vis_p.n_obs, len(types_p)))
    for i in range(vis_p.n_obs):
        w, _ = optimize.nnls(S, Xs[i])
        W_log[i] = w / w.sum() if w.sum() > 0 else 0.0
    rmse_log = _deconv_score_metrics(W_p, W_log)["rmse"]

    vis_log = vis_p.copy()
    sc.pp.normalize_total(vis_log, target_sum=1e4)
    sc.pp.log1p(vis_log)
    refused = 0.0
    try:
        _run("rctd_deconvolution", vis_log, workdir, **{"reference": ref_p, **params})
    except ValueError as err:
        if "integer" in str(err).lower() or "log1p" in str(err).lower():
            refused = 1.0
    return {
        "absent_type_leakage": leak,
        "linear_beats_log1p_rmse": float(rmse_lin < rmse_log),
        "log1p_input_refused": refused,
    }


def _find_hiri_project_dir() -> Path | None:
    import os

    candidates = []
    if os.environ.get("BIOFLOW_PROJECTS"):
        candidates.append(Path(os.environ["BIOFLOW_PROJECTS"]) / "hepatic_ischemia_reperfusion_injury")
    candidates += [
        Path("/content/bioflow_projects/hepatic_ischemia_reperfusion_injury"),
        Path.home() / "Library/CloudStorage/GoogleDrive-leflargutrerrez155@gmail.com/我的云端硬盘/bioflow_projects/hepatic_ischemia_reperfusion_injury",
        Path.home() / "bioflow_projects/hepatic_ischemia_reperfusion_injury",
    ]
    for p in candidates:
        if (p / "data/processed/PRJCA023120/PRJCA023120_reQC_v2_annotated.h5ad").exists():
            return p
    return None


@case("spatial_rctd_acute_phase_burst_trap", packages=("anndata", "scipy"))
def spatial_rctd_acute_phase_burst_trap(params, workdir, cache):
    """Acute-phase dilution trap: inject Saa1/Saa2/Mt1/Mt2 at 20-30% of spot UMI; max shift <= 0.03."""
    import anndata as ad
    from scipy import sparse

    proj = _find_hiri_project_dir()
    rng = np.random.default_rng(19)
    if proj is not None and (proj / "data/processed/GSE315482/GSE315482_R2_clean_annotated.h5ad").exists():
        a023 = ad.read_h5ad(proj / "data/processed/PRJCA023120/PRJCA023120_reQC_v2_annotated.h5ad")
        a315 = ad.read_h5ad(proj / "data/processed/GSE315482/GSE315482_R2_clean_annotated.h5ad")
        X023 = a023.X.tocsr() if sparse.issparse(a023.X) else sparse.csr_matrix(a023.X)
        X315 = (a315.layers["counts"] if "counts" in a315.layers else a315.X).tocsr()
        common = sorted(set(a023.var_names.astype(str)) & set(a315.var_names.astype(str)))
        m023, m315 = {str(g): i for i, g in enumerate(a023.var_names)}, {str(g): i for i, g in enumerate(a315.var_names)}
        X023_c, X315_c = X023[:, [m023[g] for g in common]].tocsr(), X315[:, [m315[g] for g in common]].tocsr()
        sh023 = a023.obs["condition"].astype(str).str.contains("Sham", case=False).to_numpy()
        ct023 = a023.obs["cell_type"].astype(str)
        sh315 = a315.obs["condition"].astype(str).str.contains("Sham", case=False).to_numpy()
        ct315 = a315.obs["cell_type"].astype(str)
        pools = {
            "Hepatocyte": ("023", np.flatnonzero(sh023 & ct023.str.contains("Hep", case=False).to_numpy())),
            "LSEC": ("023", np.flatnonzero(sh023 & ct023.str.contains("LSEC", case=False).to_numpy())),
            "HSC": ("023", np.flatnonzero(sh023 & ct023.str.contains("HSC", case=False).to_numpy())),
            "Cholangiocyte": ("023", np.flatnonzero(sh023 & ct023.str.contains("Chol", case=False).to_numpy())),
            "Kupffer": ("315", np.flatnonzero(sh315 & ct315.isin(["Kupffer"]).to_numpy())),
            "T_NK": ("315", np.flatnonzero(sh315 & ct315.isin(["CD4 T", "CD8 T", "Innate-like T", "NK/ILC1"]).to_numpy())),
        }
        ref_mats, ref_lbl, hold, types = [], [], {}, []
        for ct, (src, idxs) in pools.items():
            perm = rng.permutation(idxs)
            mid = len(perm) // 2
            Xs = X023_c if src == "023" else X315_c
            ref_mats.append(Xs[perm[: min(mid, 180)]]); ref_lbl.extend([ct] * min(mid, 180))
            hold[ct] = Xs[perm[mid : min(len(perm), mid + 180)]]; types.append(ct)
        ref_ad = ad.AnnData(sparse.vstack(ref_mats).tocsr(), obs=pd.DataFrame({"cell_type": ref_lbl}, index=[f"br{i:04d}" for i in range(len(ref_lbl))]), var=pd.DataFrame(index=common))
        gkeep = np.flatnonzero(np.asarray((ref_ad.X > 0).mean(axis=0)).ravel() >= 0.01)
        for g in ("Saa1", "Saa2", "Mt1", "Mt2"):
            gi = common.index(g)
            if gi not in gkeep:
                gkeep = np.append(gkeep, gi)
        gkeep = np.sort(np.unique(gkeep))
        genes_u = [common[i] for i in gkeep]
        ref_ad = ref_ad[:, gkeep].copy()
        for ct in types:
            hold[ct] = hold[ct][:, gkeep].tocsr()
        n_spots = 100
        W_true = rng.dirichlet([3.0, 1.2, 0.8, 0.6, 1.0, 1.0], size=n_spots)
        rows_base, rows_burst = [], []
        b_idx = [genes_u.index(g) for g in ("Saa1", "Saa2", "Mt1", "Mt2")]
        for i in range(n_spots):
            prof = np.zeros(len(genes_u))
            for k, ct in enumerate(types):
                v = np.asarray(hold[ct][rng.integers(0, hold[ct].shape[0], size=4)].sum(axis=0)).ravel().astype(float)
                prof += W_true[i, k] * (v / max(v.sum(), 1.0))
            c0 = rng.poisson(prof * float(rng.uniform(6000.0, 12000.0)))
            rows_base.append(c0)
            f_b = float(rng.uniform(0.20, 0.30))
            add_tot = c0.sum() * (f_b / (1.0 - f_b))
            c1 = c0.copy()
            for gi, bw in zip(b_idx, (0.40, 0.30, 0.15, 0.15)):
                c1[gi] += int(rng.poisson(add_tot * bw))
            rows_burst.append(c1)
        coords = np.column_stack([(np.arange(n_spots) % 10).astype(float), (np.arange(n_spots) // 10).astype(float)])
        ps_base = ad.AnnData(sparse.csr_matrix(np.asarray(rows_base, dtype=np.float32)), obs=pd.DataFrame(index=[f"bs{i:03d}" for i in range(n_spots)]), var=pd.DataFrame(index=genes_u))
        ps_burst = ad.AnnData(sparse.csr_matrix(np.asarray(rows_burst, dtype=np.float32)), obs=pd.DataFrame(index=[f"bs{i:03d}" for i in range(n_spots)]), var=pd.DataFrame(index=genes_u))
        ps_base.obsm["spatial"] = coords.copy(); ps_burst.obsm["spatial"] = coords.copy()
    else:
        ps_base, ref_ad, types, _ = _make_rctd_toy(absent_last=False, seed=41)
        X0 = ps_base.X.toarray().astype(np.int64)
        X1 = X0.copy()
        for i in range(X0.shape[0]):
            f_b = float(rng.uniform(0.20, 0.30))
            add_tot = X0[i].sum() * (f_b / (1.0 - f_b))
            for gi, bw in zip((0, 1, 2, 3), (0.40, 0.30, 0.15, 0.15)):
                X1[i, gi] += int(rng.poisson(add_tot * bw))
        ps_burst = ps_base.copy()
        ps_burst.X = sparse.csr_matrix(X1.astype(np.float32))

    o0 = _run("rctd_deconvolution", ps_base.copy(), workdir, **{"reference": ref_ad, **params})
    o1 = _run("rctd_deconvolution", ps_burst.copy(), workdir, **{"reference": ref_ad, **params})
    W0, W1 = o0.obsm["cell_fractions"][types].to_numpy(float), o1.obsm["cell_fractions"][types].to_numpy(float)
    return {
        "max_celltype_prop_shift": float(np.abs(W1.mean(axis=0) - W0.mean(axis=0)).max()),
        "max_spot_mae": float(np.abs(W1 - W0).mean(axis=0).max()),
    }


@case("public_liver_paired_and_visium_landmarks", packages=("scanpy", "anndata", "scipy"))
def public_liver_paired_and_visium_landmarks(params, workdir, cache):
    """Real mouse liver paired snRNA+scRNA held-out pseudo-Visium + ST_Sham_1 anatomical landmarks."""
    import tarfile
    import tempfile
    import anndata as ad
    import scanpy as sc
    from scipy import sparse, stats

    proj = _find_hiri_project_dir()
    if proj is None:
        raise FileNotFoundError("Paired liver project (PRJCA023120 + GSE315482) not found in BIOFLOW_PROJECTS")
    a023 = ad.read_h5ad(proj / "data/processed/PRJCA023120/PRJCA023120_reQC_v2_annotated.h5ad")
    a315 = ad.read_h5ad(proj / "data/processed/GSE315482/GSE315482_R2_clean_annotated.h5ad")
    X023 = a023.X.tocsr() if sparse.issparse(a023.X) else sparse.csr_matrix(a023.X)
    X315 = (a315.layers["counts"] if "counts" in a315.layers else a315.X).tocsr()

    vis = sc.read_10x_h5(proj / "data/raw/GSE315482/unpacked_RAW/GSM9429345_Spatial_liver_SedSham_rep1_filtered_feature_bc_matrix.h5")
    vis.var_names_make_unique()
    with tempfile.TemporaryDirectory() as td:
        with tarfile.open(proj / "data/raw/GSE315482/unpacked_RAW/GSM9429345_Spatial_liver_SedSham_rep1_spatial.tar.gz", "r:gz") as tf:
            tf.extractall(td, filter="data")
        pos_f = next(Path(td).rglob("tissue_positions*.csv"))
        if "barcode" in pos_f.read_text().splitlines()[0].lower():
            pos = pd.read_csv(pos_f).rename(columns={"pxl_row_in_fullres": "y", "pxl_col_in_fullres": "x"}).set_index("barcode")
        else:
            pos = pd.read_csv(pos_f, header=None, names=["barcode", "in_tissue", "array_row", "array_col", "y", "x"]).set_index("barcode")
    common_bcs = vis.obs_names.intersection(pos.index)
    vis = vis[common_bcs].copy()
    vis.obsm["spatial"] = pos.loc[common_bcs, ["x", "y"]].to_numpy(dtype=np.float64)
    vis = vis[np.asarray(vis.X.sum(axis=1)).ravel() >= 500].copy()

    ref_set = set(a023.var_names.astype(str))
    rev = {v: k for k, v in _QC4_MM10_TO_GRCM39.items()}
    def _harm(gs):
        return [g if g in ref_set else (_QC4_MM10_TO_GRCM39[g] if g in _QC4_MM10_TO_GRCM39 and _QC4_MM10_TO_GRCM39[g] in ref_set else (rev[g] if g in rev and rev[g] in ref_set else g)) for g in gs]
    m023 = {str(g): i for i, g in enumerate(a023.var_names)}
    m315, mvis = {}, {}
    for i, g in enumerate(_harm(a315.var_names.astype(str).tolist())):
        m315.setdefault(g, i)
    for i, g in enumerate(_harm(vis.var_names.astype(str).tolist())):
        mvis.setdefault(g, i)
    common_g = sorted(set(m023) & set(m315) & set(mvis))
    X_vis_c = vis.X.tocsr()[:, [mvis[g] for g in common_g]]
    keep_g = np.flatnonzero(np.asarray((X_vis_c > 0).mean(axis=0)).ravel() >= 0.01)
    genes_u = [common_g[j] for j in keep_g]
    X_vis_u = X_vis_c[:, keep_g].tocsr()
    X023_u = X023[:, [m023[common_g[j]] for j in keep_g]].tocsr()
    X315_u = X315[:, [m315[common_g[j]] for j in keep_g]].tocsr()

    sh023 = a023.obs["condition"].astype(str).str.contains("Sham", case=False).to_numpy()
    ct023 = a023.obs["cell_type"].astype(str)
    sh315 = a315.obs["condition"].astype(str).str.contains("Sham", case=False).to_numpy()
    ct315 = a315.obs["cell_type"].astype(str)
    hep_idx = np.flatnonzero(sh023 & ct023.str.contains("Hep", case=False).to_numpy())
    X_hlog = X023_u[hep_idx].toarray().astype(np.float64)
    X_hlog = np.log1p(X_hlog / np.maximum(X_hlog.sum(axis=1, keepdims=True), 1.0) * 1e4)
    g2u = {g: j for j, g in enumerate(genes_u)}
    z_hep = X_hlog[:, [g2u[g] for g in ["Glul", "Cyp2e1", "Oat", "Lect2", "Slc1a2"] if g in g2u]].mean(axis=1) - X_hlog[:, [g2u[g] for g in ["Hal", "Cyp2f2", "Sds", "Ass1", "Pck1"] if g in g2u]].mean(axis=1)
    pools = {
        "Hepatocyte_PC": ("023", hep_idx[z_hep >= np.percentile(z_hep, 70)]),
        "Hepatocyte_PP": ("023", hep_idx[z_hep <= np.percentile(z_hep, 30)]),
        "LSEC": ("023", np.flatnonzero(sh023 & ct023.str.contains("LSEC", case=False).to_numpy())),
        "HSC": ("023", np.flatnonzero(sh023 & ct023.str.contains("HSC", case=False).to_numpy())),
        "Cholangiocyte": ("023", np.flatnonzero(sh023 & ct023.str.contains("Chol", case=False).to_numpy())),
        "Kupffer": ("315", np.flatnonzero(sh315 & ct315.isin(["Kupffer"]).to_numpy())),
        "T_NK": ("315", np.flatnonzero(sh315 & ct315.isin(["CD4 T", "CD8 T", "Treg", "Innate-like T", "NK/ILC1"]).to_numpy())),
        "B": ("315", np.flatnonzero(sh315 & ct315.isin(["B", "Plasma"]).to_numpy())),
    }
    rng = np.random.default_rng(7)
    ref_mats, ref_lbl, hold, types = [], [], {}, []
    for ct, (src, idxs) in pools.items():
        if len(idxs) < 60:
            continue
        perm = rng.permutation(idxs)
        mid = len(perm) // 2
        Xs = X023_u if src == "023" else X315_u
        ref_mats.append(Xs[perm[: min(mid, 250)]]); ref_lbl.extend([ct] * min(mid, 250))
        hold[ct] = Xs[perm[mid : min(len(perm), mid + 250)]]; types.append(ct)
    ref_ad = ad.AnnData(sparse.vstack(ref_mats).tocsr(), obs=pd.DataFrame({"cell_type": ref_lbl}, index=[f"ref{i:05d}" for i in range(len(ref_lbl))]), var=pd.DataFrame(index=genes_u))

    n_spots = 150
    W_true = rng.dirichlet([2.5 if "Hep" in t else 1.0 for t in types], size=n_spots)
    ps_rows = []
    for i in range(n_spots):
        sp = np.zeros(len(genes_u))
        for k, ct in enumerate(types):
            v = np.asarray(hold[ct][rng.integers(0, hold[ct].shape[0], size=4)].sum(axis=0)).ravel().astype(float)
            sp += W_true[i, k] * (v / max(v.sum(), 1.0))
        ps_rows.append(rng.poisson(sp * float(rng.uniform(5000.0, 15000.0))))
    ps_ad = ad.AnnData(sparse.csr_matrix(np.asarray(ps_rows, dtype=np.float32)), obs=pd.DataFrame({"sample": "LiverPseudoVisium"}, index=[f"ps{i:04d}" for i in range(n_spots)]), var=pd.DataFrame(index=genes_u))
    ps_ad.obsm["spatial"] = np.column_stack([(np.arange(n_spots) % 15).astype(float), (np.arange(n_spots) // 15).astype(float)])

    out_ps = _run("rctd_deconvolution", ps_ad.copy(), workdir, **{"reference": ref_ad, **params})
    m_ps = _deconv_score_metrics(W_true, out_ps.obsm["cell_fractions"][types].to_numpy(float))

    vis_ad = ad.AnnData(X=X_vis_u.copy(), obs=vis.obs.copy(), var=pd.DataFrame(index=genes_u))
    vis_ad.obsm["spatial"] = vis.obsm["spatial"].copy()
    out_vis = _run("rctd_deconvolution", vis_ad, workdir, **{"reference": ref_ad, **params})
    F_vis = out_vis.obsm["cell_fractions"]
    Xv_arr = X_vis_u.toarray().astype(np.float64)
    Xv_log = np.log1p(Xv_arr / np.maximum(Xv_arr.sum(axis=1, keepdims=True), 1.0) * 1e4)
    return {
        "real_pseudospot_pearson_r": m_ps["pearson_r"],
        "real_pseudospot_rmse": m_ps["rmse"],
        "real_pseudospot_jsd": m_ps["mean_jsd"],
        "visium_glul_central_r": float(stats.spearmanr(F_vis["Hepatocyte_PC"], Xv_log[:, g2u["Glul"]]).statistic),
        "visium_hal_portal_r": float(stats.spearmanr(F_vis["Hepatocyte_PP"], Xv_log[:, g2u["Hal"]]).statistic),
        "visium_krt19_chol_r": float(stats.spearmanr(F_vis["Cholangiocyte"], Xv_log[:, g2u["Krt19"]]).statistic),
    }


# ---------------------------------------------------------------- BANKSY spatial domains
def _banksy_niche_toy(seed: int = 53):
    """Hex grid with two spatial tissue niches (NicheA left, NicheB right) sharing common parenchymal cells
    plus niche-resident stromal cells, so microenvironment neighborhood cleanly resolves the domain boundary."""
    import anndata as ad
    import scanpy as sc

    rng = np.random.default_rng(seed)
    n_rows, n_cols = 20, 24
    genes = [f"NicheA_{i}" for i in range(8)] + [f"NicheB_{i}" for i in range(8)] + [f"House_{i}" for i in range(120)]
    coords, rows_x, true_dom = [], [], []
    for r in range(n_rows):
        for c in range(n_cols):
            x = c + 0.5 * (r % 2)
            y = r * np.sqrt(3) / 2
            dom = "NicheA" if c < (n_cols // 2) else "NicheB"
            is_resident = rng.uniform() < 0.55
            mu = np.full(len(genes), 0.6, dtype=float)
            mu[16:40] = 6.0
            if dom == "NicheA":
                mu[:8] = 14.0 if is_resident else 2.2
                mu[8:16] = 0.2
            else:
                mu[:8] = 0.2
                mu[8:16] = 14.0 if is_resident else 2.2
            rows_x.append(rng.poisson(mu * rng.lognormal(0, 0.15)))
            coords.append((x, y))
            true_dom.append(dom)
    obs = pd.DataFrame(
        {"sample": "Sec1", "true_domain": true_dom},
        index=[f"sp_{i:04d}" for i in range(len(coords))],
    )
    a = ad.AnnData(np.asarray(rows_x, dtype=np.float32), obs=obs, var=pd.DataFrame(index=genes))
    a.obsm["spatial"] = np.asarray(coords, dtype=float)
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    return a


@case("banksy_planted_niche", packages=("scanpy", "sklearn"))
def banksy_planted_niche(params, workdir, cache):
    """Mixed-cell-type spatial niches must be segmented accurately by BANKSY neighborhood augmentation."""
    from sklearn.metrics import adjusted_rand_score

    a = _banksy_niche_toy()
    markers = {
        "NicheA": [f"NicheA_{i}" for i in range(6)],
        "NicheB": [f"NicheB_{i}" for i in range(6)],
    }
    out = _run(
        "banksy_spatial_domains",
        a,
        workdir,
        **{"markers": markers, "key": "domain", "lambda_param": 0.8, "resolution": 0.3, "min_score": 0.1, **params},
    )
    ari = adjusted_rand_score(out.obs["true_domain"].astype(str), out.obs["domain"].astype(str))
    acc = float((out.obs["true_domain"].astype(str) == out.obs["domain"].astype(str)).mean())
    return {"ari": float(ari), "label_accuracy": acc}


@case("banksy_section_isolation_trap", packages=("scanpy", "sklearn"))
def banksy_section_isolation_trap(params, workdir, cache):
    """Two sections with identical (x, y) coordinates must never leak neighborhood signal across sections."""
    import anndata as ad

    coords = np.array([[float(i % 6), float(i // 6)] for i in range(36)], dtype=float)
    genes = [f"M_{i}" for i in range(6)] + [f"G_{i}" for i in range(24)]
    X1 = np.full((36, 30), 4.5, dtype=np.float32)
    X1[:18, :3] = 8.0
    X2 = np.zeros((36, 30), dtype=np.float32)  # constant zero expression in Section 2
    obs = pd.DataFrame(
        {"sample": ["Sec1"] * 36 + ["Sec2"] * 36},
        index=[f"s1_{i}" for i in range(36)] + [f"s2_{i}" for i in range(36)],
    )
    a = ad.AnnData(np.vstack([X1, X2]), obs=obs, var=pd.DataFrame(index=genes))
    a.obsm["spatial"] = np.vstack([coords, coords])
    a.uns["log1p"] = {"base": None}

    refused = 0.0
    try:
        _run("banksy_spatial_domains", a.copy(), workdir)
    except ValueError as err:
        refused = float("markers is required" in str(err))

    # Give Section 2 tiny uniform values on 2 genes so Z in Section 2 is constant across all 36 spots;
    # if Section 1 leaked into Section 2's spatial kNN graph, Section 2's first 18 vs last 18 spots would differ!
    a2 = a.copy()
    out = _run("banksy_spatial_domains", a2, workdir, allow_unlabelled=True, resolution=0.3)
    m0_norms = np.asarray(out.uns["banksy"]["m0_l2_by_obs"], dtype=float)
    sec2_norms = m0_norms[36:]
    # All 36 spots of uniform Section 2 must have identical neighborhood M0 norm (zero spatial gradient from Sec1)
    leak = float(np.max(sec2_norms) - np.min(sec2_norms) > 1e-4)
    return {"cross_section_leakage": leak, "refused_missing_markers": refused}


# ---------------------------------------------------------------- survival (survival_cox_km)
def _survival_toy(seed: int = 61, n: int = 180, planted: bool = True):
    import anndata as ad

    rng = np.random.default_rng(seed)
    age = rng.normal(60.0, 10.0, n)
    n_genes = 32
    X = rng.normal(0.0, 1.0, (n, n_genes)).astype(np.float32)
    genes = ["Onco1", "Prot1"] + [f"NullG{i:02d}" for i in range(n_genes - 2)]
    age_z = (age - age.mean()) / age.std()
    linpred = 0.35 * age_z + (1.05 * X[:, 0] - 1.05 * X[:, 1] if planted else 0.0)
    hazard = 0.04 * np.exp(linpred)
    event_time = rng.exponential(1.0 / hazard)
    censor_time = rng.exponential(1.0 / 0.015, n)
    obs_time = np.minimum(event_time, censor_time)
    event = (event_time <= censor_time).astype(int)
    obs = pd.DataFrame(
        {
            "patient": [f"P{i:03d}" for i in range(n)],
            "time": np.round(obs_time, 4),
            "event": event,
            "age": np.round(age, 2),
        },
        index=[f"P{i:03d}" for i in range(n)],
    )
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


@case("survival_planted_hazard", packages=("statsmodels", "anndata"))
def survival_planted_hazard(params, workdir, cache):
    """Planted Onco1 (HR > 1) and Prot1 (HR < 1) adjusted for clinical age."""
    a = _survival_toy(planted=True)
    out = _run("survival_cox_km", a, workdir, **{"time_col": "time", "event_col": "event", "covariates": ["age"], **params})
    cox = out.uns["survival_cox"].set_index("feature")
    recall = float((cox.loc[["Onco1", "Prot1"], "padj"] < 0.01).mean())
    sign_ok = float(cox.loc["Onco1", "hr"] > 1.5 and cox.loc["Prot1", "hr"] < (1.0 / 1.5))
    nulls = [g for g in cox.index if g.startswith("NullG")]
    fp = float((cox.loc[nulls, "padj"] < 0.05).mean()) if nulls else 0.0
    return {"planted_recall": recall, "sign_match": sign_ok, "background_false_positive_share": fp}


@case("survival_null_and_trap", packages=("statsmodels", "anndata"))
def survival_null_and_trap(params, workdir, cache):
    """Null survival calibration, time-varying PH violation detection, and underpowered/missing refusal."""
    import anndata as ad

    a_null = _survival_toy(seed=67, planted=False)
    out_null = _run("survival_cox_km", a_null, workdir, **{"time_col": "time", "event_col": "event", **params})
    cox_null = out_null.uns["survival_cox"]
    fp = float((cox_null["padj"] < 0.05).mean())

    # Crossing-hazards trap: GroupB has high early hazard (t < 1.0) and very low late hazard (t >= 1.0)
    rng = np.random.default_rng(73)
    n_half = 120
    t_ref = rng.exponential(2.0, n_half)
    # Piecewise hazard for GroupB: 55% fail very early (~0.15), 45% survive very long (~12.0)
    early = rng.uniform(size=n_half) < 0.55
    t_cross = np.where(early, rng.exponential(0.12, n_half), 1.5 + rng.exponential(12.0, n_half))
    obs_ph = pd.DataFrame(
        {
            "time": np.concatenate([t_ref, t_cross]),
            "event": np.ones(2 * n_half, dtype=int),
            "arm": ["Ctrl"] * n_half + ["CrossArm"] * n_half,
        },
        index=[f"S{i}" for i in range(2 * n_half)],
    )
    a_ph = ad.AnnData(np.zeros((2 * n_half, 1), dtype=np.float32), obs=obs_ph, var=pd.DataFrame(index=["G0"]))
    out_ph = _run("survival_cox_km", a_ph, workdir, time_col="time", event_col="event", group_col="arm", reference="Ctrl", features=[])
    ph_flagged = float(bool(out_ph.uns["survival_cox"].iloc[0]["ph_violated"]))

    refused_missing = 0.0
    try:
        _run("survival_cox_km", a_null, workdir)
    except ValueError:
        refused_missing = 1.0
    refused_few = 0.0
    a_few = a_null.copy()
    a_few.obs["event"] = [1, 1] + [0] * (a_few.n_obs - 2)
    try:
        _run("survival_cox_km", a_few, workdir, time_col="time", event_col="event")
    except ValueError:
        refused_few = 1.0
    return {
        "false_positive_share": fp,
        "ph_violation_detected": ph_flagged,
        "invalid_refused": float(refused_missing == 1.0 and refused_few == 1.0),
    }


# ---------------------------------------------------------------- scDblFinder (R) & InMoose edgeR QLF
@case("sc_scdblfinder_planted", packages=("anndata", "scipy"))
def sc_scdblfinder_planted(params, workdir, cache):
    """6 toy samples with 8 % planted heterotypic doublets scored by Bioconductor scDblFinder."""
    a = _run("doublet_scdblfinder", _with_doublets(workdir, cache, 0.08), workdir, **{**params, "remove": False})
    return _doublet_metrics(a)


@case("sc_scdblfinder_none", packages=("anndata", "scipy"))
def sc_scdblfinder_none(params, workdir, cache):
    """No planted doublets: scDblFinder must keep singlet false positives <= 5 %."""
    a = _run("doublet_scdblfinder", _with_doublets(workdir, cache, 0.0), workdir, **{**params, "remove": False})
    return _doublet_metrics(a)


@case("edger_qlf_planted_de", packages=("inmoose", "anndata"))
def edger_qlf_planted_de(params, workdir, cache):
    """4 vs 4 bulk RNA-seq counts with planted up/down genes tested via InMoose edgeR QLF."""
    a = toydata.make_bulk(n_per_group=4)
    a = _run("bulk_qc_filter", a, workdir)
    a = _run("bulk_edger_qlf", a, workdir, **{"treated": "IR", "reference": "Sham", **params})
    de = a.uns["bulk_de"]
    t = de.set_index("gene")
    lfc_err = abs(t.loc[toydata.BULK_UP, "log2FoldChange"].median() - toydata.BULK_LFC)
    exclude = toydata.BULK_UP + toydata.BULK_DOWN + list(toydata.CELL_TYPES["Neutrophil"])
    return {
        "planted_recall": _de_share(de, toydata.BULK_UP + toydata.BULK_DOWN),
        "median_lfc_error": float(lfc_err),
        "background_false_positive_share": _background_fp(de, exclude),
    }


@case("edger_qlf_null", packages=("inmoose", "anndata"))
def edger_qlf_null(params, workdir, cache):
    """Null bulk counts: edgeR QLF must maintain calibrated FDR."""
    a = toydata.make_bulk(n_per_group=4, effect=0.0)
    a = _run("bulk_qc_filter", a, workdir)
    a = _run("bulk_edger_qlf", a, workdir, **{"treated": "IR", "reference": "Sham", **params})
    de = a.uns["bulk_de"]
    return {"false_positive_share": float((de["padj"].fillna(1) < 0.05).mean())}


@case("edger_qlf_requires_contrast", packages=("inmoose", "anndata"))
def edger_qlf_requires_contrast(params, workdir, cache):
    """Missing contrast levels must be refused."""
    a = toydata.make_bulk(n_per_group=3)
    a.layers["counts"] = a.X.copy()
    try:
        _run("bulk_edger_qlf", a, workdir)
    except ValueError as err:
        return {"refused": float("treated and reference" in str(err))}
    return {"refused": 0.0}


# ---------------------------------------------------------------- reviewed extra cases (bioflow.checks)
EXTRA = Path(__file__).with_name("bench_extra")


def load_file(path) -> list[str]:
    """Import a case file (bench_extra/<case>.py or a pending learn/inbox/checks/<case>/case.py) and
    return the case names it registered. Loading the same file again replaces its own cases; a name
    that an existing case already uses is refused."""
    import importlib.util

    path = Path(path)
    modname = f"bioflow_bench_extra_{path.parent.name}_{path.stem}"
    before = dict(REGISTRY)
    spec = importlib.util.spec_from_file_location(modname, path)
    mod = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(mod)
    except Exception:
        REGISTRY.clear(); REGISTRY.update(before)
        raise
    names = [k for k, v in REGISTRY.items() if v["fn"].__module__ == modname]
    clash = [k for k in names if k in before and before[k]["fn"].__module__ != modname]
    if clash:
        REGISTRY.clear(); REGISTRY.update(before)
        raise ValueError(f"{path.name}: case name already used: {', '.join(clash)}")
    for k in names:
        REGISTRY[k]["file"] = str(path)
    return names


def _load_extra() -> None:
    if not EXTRA.is_dir():
        return
    for f in sorted(EXTRA.glob("*.py")):
        if f.name.startswith("_"):
            continue
        try:
            load_file(f)
        except Exception as e:  # noqa: BLE001 - one broken reviewed case must not hide all the others
            warnings.warn(f"bench_extra/{f.name} failed to load: {e}")


_load_extra()
