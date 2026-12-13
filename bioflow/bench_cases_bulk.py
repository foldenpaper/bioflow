"""Benchmark cases for the bulk cards added after the PPT review (2026-12-10): limma-voom, three-method consensus,
immune infiltration, multi-group rescue patterns, PPI hubs and upstream transcription factors.

Imported at the end of bioflow/bench_cases.py, so the cases register in the same REGISTRY.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import toydata
from .bench_cases import _background_fp, _de_share, _run, case

BULK_ALL = toydata.BULK_UP + toydata.BULK_DOWN


def _planted_de_scores(de: pd.DataFrame) -> dict:
    t = de.set_index("gene")
    lfc_err = abs(t.loc[toydata.BULK_UP, "log2FoldChange"].median() - toydata.BULK_LFC)
    exclude = BULK_ALL + list(toydata.CELL_TYPES["Neutrophil"])
    return {"planted_recall": _de_share(de, BULK_ALL), "median_lfc_error": float(lfc_err),
            "background_false_positive_share": _background_fp(de, exclude)}


# ---------------------------------------------------------------- limma-voom
@case("voom_planted_de", packages=("anndata",))
def voom_planted_de(params, workdir, cache):
    """4 vs 4 bulk counts with planted up/down genes, limma-voom in R."""
    a = _run("bulk_qc_filter", toydata.make_bulk(n_per_group=4), workdir)
    a = _run("bulk_limma_voom", a, workdir, **{"treated": "IR", "reference": "Sham", **params})
    return _planted_de_scores(a.uns["bulk_de"])


@case("voom_null", packages=("anndata",))
def voom_null(params, workdir, cache):
    """Null bulk counts (same data as bulk_null): limma-voom must keep FDR calibrated."""
    a = toydata.make_bulk(n_per_group=4, lfc=0.0, same_composition=True, seed=21)
    a = _run("bulk_qc_filter", a, workdir)
    a = _run("bulk_limma_voom", a, workdir, **{"treated": "IR", "reference": "Sham", **params})
    de = a.uns["bulk_de"]
    return {"false_positive_share": float((de["padj"].fillna(1) < 0.05).mean())}


@case("voom_refuses_log_values", packages=("anndata",))
def voom_refuses_log_values(params, workdir, cache):
    """log CPM passed where counts belong must be refused."""
    a = _run("bulk_qc_filter", toydata.make_bulk(n_per_group=3), workdir)
    a.layers["counts"] = np.asarray(a.layers["log_cpm"], dtype=float)
    try:
        _run("bulk_limma_voom", a, workdir, **{"treated": "IR", "reference": "Sham", **params})
    except ValueError as err:
        return {"refused": float("counts" in str(err))}
    return {"refused": 0.0}


# ---------------------------------------------------------------- three-method consensus
@case("consensus_planted_de", packages=("anndata",))
def consensus_planted_de(params, workdir, cache):
    """4 vs 4 bulk counts with planted genes; consensus of DESeq2, edgeR and limma-voom."""
    a = _run("bulk_qc_filter", toydata.make_bulk(n_per_group=4), workdir)
    a = _run("bulk_de_consensus", a, workdir, **{"treated": "IR", "reference": "Sham", **params})
    t = a.uns["bulk_de_consensus"].set_index("gene")
    exclude = BULK_ALL + list(toydata.CELL_TYPES["Neutrophil"])
    bg = t.drop(exclude, errors="ignore")
    bg = bg[bg.index.str.startswith("Gene")]
    return {"planted_recall": float((t.loc[BULK_ALL, "consensus"] != 0).mean()),
            "background_false_positive_share": float((bg["consensus"] != 0).mean())}


@case("consensus_null", packages=("anndata",))
def consensus_null(params, workdir, cache):
    """Null bulk counts: the three methods must not agree on noise."""
    a = toydata.make_bulk(n_per_group=4, lfc=0.0, same_composition=True, seed=21)
    a = _run("bulk_qc_filter", a, workdir)
    a = _run("bulk_de_consensus", a, workdir, **{"treated": "IR", "reference": "Sham", **params})
    t = a.uns["bulk_de_consensus"]
    return {"false_positive_share": float((t["consensus"] != 0).mean())}


# ---------------------------------------------------------------- immune infiltration
MCP_GENES = ("https://raw.githubusercontent.com/ebecht/MCPcounter/b6eac73e91c246fcff0bb1a5c68a816cd588fc48/"
             "Signatures/genes.txt", "408f6c5d02c8f9bd2f1599c598367881853520934f8ce398a4886a8b296922bb")


def _mcp_markers() -> pd.DataFrame:
    from .bench_cases import _fetch_public_bench
    f = _fetch_public_bench("mcpcounter_genes.txt", *MCP_GENES)
    t = pd.read_csv(f, sep="\t", dtype=str)
    return t.rename(columns={"HUGO symbols": "gene", "Cell population": "population"})[["gene", "population"]]


def _immune_toy(n: int = 12, seed: int = 5):
    """Human-symbol TPM mixtures: each MCP-counter population's markers scale with its planted abundance."""
    import anndata as ad
    rng = np.random.default_rng(seed)
    mk = _mcp_markers()
    pops = sorted(mk["population"].unique())
    ab = pd.DataFrame(rng.uniform(0.05, 1.0, (n, len(pops))), columns=pops,
                      index=[f"S{i + 1}" for i in range(n)])
    bg = [f"BG{i}" for i in range(500)]
    genes = list(mk["gene"]) + bg
    X = rng.lognormal(2.0, 1.0, (n, len(genes)))  # background TPM
    for j, (g, pop) in enumerate(zip(mk["gene"], mk["population"])):
        X[:, j] = 200 * ab[pop].to_numpy() * rng.lognormal(0, 0.15, n) + rng.lognormal(0, 0.5, n)
    obs = pd.DataFrame({"sample": ab.index, "condition": ["A", "B"] * (n // 2)}, index=ab.index)
    a = ad.AnnData(X, obs=obs)
    a.var_names = genes
    a.var_names_make_unique()
    a.layers["tpm"] = a.X.copy()
    return a, ab


@case("immune_mcp_planted", packages=("anndata", "scipy"))
def immune_mcp_planted(params, workdir, cache):
    """MCP-counter scores against planted abundances (human symbols, 12 samples)."""
    from scipy.stats import spearmanr
    a, ab = _immune_toy()
    a = _run("bulk_immune_infiltration", a, workdir, **{"species": "human", **params})
    s = a.uns["immune_scores"]
    rs = []
    for pop in ab.columns:
        x = s[s["cell_type"] == pop].set_index("sample")["score"].reindex(ab.index)
        if x.notna().sum() > 3:
            rs.append(spearmanr(x, ab[pop])[0])
    return {"median_spearman": float(np.median(rs)) if rs else 0.0}


@case("immune_refuses_log_values", packages=("anndata",))
def immune_refuses_log_values(params, workdir, cache):
    """log2 values in the TPM layer must be refused."""
    a, _ = _immune_toy(n=6)
    a.layers["tpm"] = np.log2(a.layers["tpm"] + 1)
    try:
        _run("bulk_immune_infiltration", a, workdir, **{"species": "human", **params})
    except ValueError as err:
        return {"refused": float("linear-scale" in str(err))}
    return {"refused": 0.0}


# ---------------------------------------------------------------- control / model / drug rescue
ROLES = {"control": "Control", "model": "Model", "drug": "Drug"}


def _rescue_run(rescue: bool, params, workdir):
    from .refdata import make_three_group
    a = make_three_group(rescue=rescue)
    a = _run("bulk_qc_filter", a, workdir)
    return a, _run("bulk_multigroup_rescue", a, workdir, **{**ROLES, "parts": {"mfuzz": False}, **params})


@case("rescue_planted", packages=("anndata",))
def rescue_planted(params, workdir, cache):
    """40 disease genes, 20 brought back to control by the drug: rescue rate 0.5."""
    a, out = _rescue_run(True, params, workdir)
    t = out.uns["multigroup_rescue"].set_index("gene")
    truth = a.var["truth"].reindex(t.index)
    called = t["rescued"] == 1
    planted = truth == "rescued"
    s = out.uns["multigroup_summary"]
    return {"rescue_rate_error": abs(float(s["rescue_rate"]) - 0.5),
            "rescued_recall": float(called[planted].mean()),
            "rescued_precision": float(planted[called].mean()) if called.any() else 0.0}


@case("rescue_null_drug", packages=("anndata",))
def rescue_null_drug(params, workdir, cache):
    """The drug arm equals the model arm: nothing is rescued."""
    _, out = _rescue_run(False, params, workdir)
    r = out.uns["multigroup_summary"]["rescue_rate"]
    return {"rescue_rate": float(r) if r == r else 0.0}


@case("rescue_requires_roles", packages=("anndata",))
def rescue_requires_roles(params, workdir, cache):
    """No control / model / drug given: refuse instead of guessing from level order."""
    from .refdata import make_three_group
    a = _run("bulk_qc_filter", make_three_group(), workdir)
    try:
        _run("bulk_multigroup_rescue", a, workdir, **params)
    except ValueError as err:
        return {"refused": float("control, model and drug" in str(err))}
    return {"refused": 0.0}


# ---------------------------------------------------------------- PPI hubs (needs the STRING download)
PROTEASOME = [f"PSMA{i}" for i in range(1, 8)] + [f"PSMB{i}" for i in range(1, 8)] + \
    [f"PSMC{i}" for i in range(1, 7)] + [f"PSMD{i}" for i in range(1, 5)]
UNRELATED = ["ADAMTS9", "CDH23", "SLC22A6", "KCNJ16", "TAS2R4", "OR2T4", "MUC16", "CCDC168", "ZNF781", "TTLL6",
             "SPATA31A1", "C1orf87", "FAM83B", "LRRIQ1", "CFAP47", "DNAH8", "USH2A", "PKHD1L1", "TMEM132D",
             "SLC6A18", "KRTAP5-1", "CNTNAP4", "PCDHB2", "OTOP1", "GPR149", "NLRP7", "SPEM2", "TEX15", "CDHR4",
             "RBM44", "OR4C6", "ZFP57", "LRP1B", "CSMD3", "FAT3", "TRPM1", "ABCA13", "CUBN", "HMCN1", "SYNE2"]


@case("ppi_known_complex", packages=("anndata",))
def ppi_known_complex(params, workdir, cache):
    """Proteasome subunits mixed with unrelated genes: hubs must be the subunits, in one component."""
    import anndata as ad
    a = ad.AnnData(np.zeros((1, 1)))
    a = _run("ppi_stringdb_hubs", a, workdir, **{"genes": PROTEASOME + UNRELATED, "species": "human", **params})
    n = a.uns["ppi_nodes"].set_index("gene")
    hubs = a.uns["ppi"]["hubs"]
    comp = n.loc[[g for g in PROTEASOME if g in n.index], "component"]
    return {"hub_precision": float(np.mean([h in PROTEASOME for h in hubs])) if hubs else 0.0,
            "complex_in_one_component": float(comp.nunique() == 1 and len(comp) >= 20)}


@case("ppi_refuses_tiny_list", packages=("anndata",))
def ppi_refuses_tiny_list(params, workdir, cache):
    """Only 2 genes: refuse."""
    import anndata as ad
    a = ad.AnnData(np.zeros((1, 1)))
    try:
        _run("ppi_stringdb_hubs", a, workdir, **{"genes": ["TP53", "MDM2"], **params})
    except ValueError as err:
        return {"refused": float("only 2 genes" in str(err))}
    return {"refused": 0.0}


# ---------------------------------------------------------------- upstream TFs
ISG = ["IFIT1", "IFIT2", "IFIT3", "ISG15", "MX1", "MX2", "OAS1", "OAS2", "OAS3", "OASL", "RSAD2", "IFI44",
       "IFI44L", "IFI6", "IFI27", "IRF7", "XAF1", "HERC5", "IFIH1", "BST2", "USP18", "CMPK2", "EPSTI1"]


@case("tf_chea3_interferon", packages=("anndata", "requests"))
def tf_chea3_interferon(params, workdir, cache):
    """Interferon-stimulated genes: STAT1/2 or IRF must lead ChEA3."""
    import anndata as ad
    a = _run("tf_upstream_regulators", ad.AnnData(np.zeros((1, 1))), workdir,
             **{"genes": ISG, "species": "human", "parts": ["chea3"], **params})
    t = a.uns["tf_regulators"]
    t = t[t["library"] == "Integrated--meanRank"].sort_values("Rank").head(5)
    return {"expected_tf_in_top5": float(t["TF"].str.match(r"^(STAT[12]|IRF\d)$").any())}


@case("tf_refuses_tiny_list", packages=("anndata",))
def tf_refuses_tiny_list(params, workdir, cache):
    import anndata as ad
    try:
        _run("tf_upstream_regulators", ad.AnnData(np.zeros((1, 1))), workdir, **{"genes": ["STAT1", "IRF7"], **params})
    except ValueError as err:
        return {"refused": float("fewer than 5" in str(err))}
    return {"refused": 0.0}


# ---------------------------------------------------------------- bulk_wgcna (2026-12-11)
@case("wgcna_simulated_modules", packages=("anndata",))
def wgcna_simulated_modules(params, workdir, cache):
    """WGCNA's own simulation (simulateDatExpr5Modules): the five planted modules must land in five distinct found
    modules (each planted module's majority), the green module must correlate most positively and the brown module
    most negatively with the trait, as the simulation built them."""
    from . import refdata
    a = refdata.wgcna_simulated()
    a = _run("bulk_wgcna", a, workdir, **{"gs_trait": "condition_high", **params})
    g = a.uns["wgcna_genes"]
    truth = pd.Series(a.var["truth"].to_numpy(), index=g.index)
    tab = pd.crosstab(truth, g["color"])
    planted = [m for m in ("turquoise", "blue", "brown", "yellow", "green") if m in tab.index]
    found = tab.drop(columns="grey", errors="ignore")
    best = {m: found.loc[m].idxmax() for m in planted}
    mt = a.uns["wgcna_module_trait"]
    mt = mt[mt["trait"] == "condition_high"].set_index("module")["cor"].drop("MEgrey", errors="ignore")
    # the found module that holds most of the planted green / brown genes
    return {"distinct_modules": float(len(set(best.values())) == len(planted)),
            "green_most_positive": float(mt.idxmax() == "ME" + best["green"]),
            "brown_most_negative": float(mt.idxmin() == "ME" + best["brown"])}


@case("wgcna_refuses_few_samples", packages=("anndata",))
def wgcna_refuses_few_samples(params, workdir, cache):
    """Ten samples: WGCNA's FAQ advises against fewer than 15, so the card must refuse."""
    from . import refdata
    a = refdata.wgcna_simulated()[:10].copy()
    try:
        _run("bulk_wgcna", a, workdir, **params)
    except ValueError as err:
        return {"refused": float("samples" in str(err))}
    return {"refused": 0.0}


# ---------------------------------------------------------------- bulk_ml_biomarkers (2026-12-11)
@case("ml_planted_markers", packages=("anndata",))
def ml_planted_markers(params, workdir, cache):
    """20 + 20 samples, 40 genes, the first 4 shifted by 1.5 SD in group B: LASSO must keep most planted markers,
    the consensus of LASSO and random forest must hold only planted markers, and their ROC AUCs must be high."""
    from . import refdata
    a = refdata.ml_toy()
    a = _run("bulk_ml_biomarkers", a, workdir, **{"genes": a.uns["_ref_genes"], **params})
    truth = set(a.var_names[a.var["truth"].to_numpy()])
    sel = a.uns["ml_selected"]
    lasso = set(sel.loc[sel["method"] == "lasso", "gene"])
    cons = a.uns["ml_biomarkers"]["consensus"]
    roc = a.uns["ml_roc"] if "ml_roc" in a.uns else pd.DataFrame({"auc": [0.0]})
    return {"lasso_recall": len(lasso & truth) / len(truth),
            "consensus_precision": (len(set(cons) & truth) / len(cons)) if cons else 0.0,
            "min_consensus_auc": float(roc["auc"].min())}


@case("ml_refuses_few_samples", packages=("anndata",))
def ml_refuses_few_samples(params, workdir, cache):
    """Four samples per group cannot carry 10-fold cross-validated selection: the card must refuse."""
    from . import refdata
    a = refdata.ml_toy(n_per_group=4)
    try:
        _run("bulk_ml_biomarkers", a, workdir, **{"genes": a.uns["_ref_genes"], **params})
    except ValueError as err:
        return {"refused": float("samples per group" in str(err))}
    return {"refused": 0.0}


# ---------------------------------------------------------------- bulk_prognostic_model (2026-12-11)
@case("pm_planted_hazard", packages=("anndata",))
def pm_planted_hazard(params, workdir, cache):
    """200 patients, 40 genes, G01 / G02 hazardous and G03 / G04 protective (log HR 0.7 per SD): LASSO-Cox must keep
    most planted genes, the high-risk group must do worse, and the risk score's AUC at the median event time must be
    useful."""
    from . import refdata
    a = refdata.pm_toy()
    a = _run("bulk_prognostic_model", a, workdir,
             **{"genes": a.uns["_ref_genes"], "parts": {"nomogram": False}, **params})
    truth = set(a.var_names[a.var["truth"].to_numpy()])
    pm = a.uns["prognostic_model"]
    roc = a.uns["pm_timeroc"]
    return {"lasso_recall": len(set(pm["signature"]) & truth) / len(truth),
            "high_risk_worse": float(pm["hr_high"] > 1 and pm["logrank_pvalue"] < 0.05),
            "auc_median_time": float(roc["auc"].iloc[len(roc) // 2])}


@case("pm_refuses_few_events", packages=("anndata",))
def pm_refuses_few_events(params, workdir, cache):
    """Six events cannot carry a cross-validated Cox model: the card must refuse."""
    from . import refdata
    a = refdata.pm_toy(events=6)
    try:
        _run("bulk_prognostic_model", a, workdir, **{"genes": a.uns["_ref_genes"], **params})
    except ValueError as err:
        return {"refused": float("events" in str(err))}
    return {"refused": 0.0}


# ---------------------------------------------------------------- bulk_batch_correction (2026-12-11)
@case("batch_planted_shift", packages=("anndata",))
def batch_planted_shift(params, workdir, cache):
    """Toy bulk counts, 6 + 6 samples in two balanced batches (batch 2 shifted by one fixed factor per gene,
    refdata.batch_toy) with planted IR genes: after ComBat-seq the median batch fraction must at least halve and the
    planted genes must keep their condition fraction."""
    from . import refdata, toydata
    a = refdata.batch_toy()
    a = _run("bulk_batch_correction", a, workdir, **{"n_cpus": 1, "parts": {"pca": False}, **params})
    vp = a.uns["batch_varpart"]
    med = vp[vp["variable"] == "batch"].groupby("data")["fraction"].median()
    planted = set(toydata.BULK_UP + toydata.BULK_DOWN)
    after = vp[(vp["data"] == "after") & (vp["variable"] == "condition") & vp["gene"].isin(planted)]
    return {"batch_fraction_ratio": float(med["after"] / med["before"]) if med["before"] > 0 else 1.0,
            "planted_condition_fraction": float(after["fraction"].median()) if len(after) else 0.0}


@case("batch_refuses_confounded", packages=("anndata",))
def batch_refuses_confounded(params, workdir, cache):
    """Each batch holds one condition: batch and condition cannot be separated, the card must refuse."""
    from . import methods as M
    from . import toydata
    a = M.run("bulk_qc_filter", toydata.make_bulk(n_per_group=4, n_background=300), None)
    a.obs["batch"] = a.obs["condition"].astype(str).map({"Sham": "B1", "IR": "B2"})
    try:
        _run("bulk_batch_correction", a, workdir, **params)
    except ValueError as err:
        return {"refused": float("confounded" in str(err))}
    return {"refused": 0.0}
