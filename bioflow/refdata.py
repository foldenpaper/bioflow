"""Reference data sets for bioflow dev verify-official beyond pasilla / airway / fgsea (added 2026-12-10 with the bulk
cards from the PPT review). Each loader returns an AnnData; verify_official merges DATASETS and DATASET_R.

All files are pinned by commit and SHA-256 and cached under ~/.cache/bioflow/bench_public.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

PKG = Path(__file__).resolve().parent
IMMUNEDECONV = "https://raw.githubusercontent.com/omnideconv/immunedeconv/b3fce49bb27b5ae14127e98d94ec95b75b57f94b/data/"
IMMUNEDECONV_SHA = {
    "dataset_racle.rda": "7a3e69c89b16df3986e4d02f3dbba949be3c61321d2173a7356c1ac67ce2bef0",
    "dataset_petitprez.rda": "cc8e482b869e59f20913956aad8c7584a1e9b7db538c8217a9cdaa0afaf078ca",
}


def _fetch(name: str, url: str, sha: str) -> Path:
    from .bench_cases import _fetch_public_bench
    return _fetch_public_bench(name, url, sha)


def _rscript(script: str, params: dict, packages: tuple = ()):
    from . import rcall
    return rcall.run_script(PKG / "r" / script, {}, params, packages=packages, tag="refdata")


def _immunedeconv(name: str, species: str):
    """immunedeconv example data: TPM (genes x samples) with flow-cytometry fractions in uns['truth']."""
    import anndata as ad
    f = _fetch(f"{name}.rda", IMMUNEDECONV + f"{name}.rda", IMMUNEDECONV_SHA[f"{name}.rda"])
    res = _rscript("ref_data_immunedeconv.R", {"rda": str(f), "object": name})
    expr = res["tables"]["expr"]
    expr = expr[~expr.index.duplicated()]
    samples = [str(c) for c in expr.columns]
    obs = pd.DataFrame({"sample": samples, "condition": "all"}, index=samples)
    a = ad.AnnData(expr.T.to_numpy(dtype=float), obs=obs)
    a.var_names = expr.index.astype(str)
    a.layers["tpm"] = a.X.copy()
    a.uns["truth"] = res["tables"]["truth"]
    a.uns["species"] = species
    return a


def racle():
    """Racle et al. 2017 (EPIC): 4 human PBMC samples, RNA-seq TPM with flow-cytometry fractions."""
    return _immunedeconv("dataset_racle", "human")


def petitprez():
    """Petitprez et al. 2020 (mMCP-counter): 6 mouse blood / spleen samples, TPM with flow-cytometry fractions."""
    return _immunedeconv("dataset_petitprez", "mouse")


def parathyroid():
    """parathyroidSE 48 h (Haglund et al. 2012): Control / DPN / OHT, one sample per patient and treatment."""
    import anndata as ad
    res = _rscript("ref_data_parathyroid.R", {}, ("parathyroidSE", "SummarizedExperiment", "DESeq2"))
    cnt = res["tables"]["counts"]            # genes x samples
    obs = res["tables"]["samples"].astype(str)
    obs["sample"] = obs.index.astype(str)
    obs = obs.rename(columns={"treatment": "condition"})
    return ad.AnnData(cnt.T.astype(float).loc[obs.index], obs=obs[["sample", "condition", "patient"]])


DATASETS = {"racle": racle, "petitprez": petitprez, "parathyroid": parathyroid}
DATASET_R: dict[str, tuple] = {"parathyroid": ("parathyroidSE", "SummarizedExperiment", "DESeq2")}


def truth_long(a) -> pd.DataFrame:
    """uns['truth'] as one row per sample and cell type (columns sample, cell_type, true_fraction)."""
    t = a.uns["truth"]
    if {"sample", "cell_type", "true_fraction"} <= set(t.columns):
        return t[["sample", "cell_type", "true_fraction"]].copy()
    t = t.rename(columns={"Sample Name": "sample"})
    return t.melt(id_vars="sample", var_name="cell_type", value_name="true_fraction")


def pickrell():
    """Pickrell et al. 2010: 69 Yoruba lymphoblastoid cell lines (40 female, 29 male), gene counts."""
    import anndata as ad
    res = _rscript("ref_data_pickrell.R", {}, ("tweeDEseqCountData", "Biobase"))
    cnt = res["tables"]["counts"]
    obs = res["tables"]["samples"].astype(str)
    obs["sample"] = obs.index.astype(str)
    return ad.AnnData(cnt.T.astype(float).loc[obs.index], obs=obs[["sample", "condition"]])


DATASETS["pickrell"] = pickrell
DATASET_R["pickrell"] = ("tweeDEseqCountData", "Biobase")


def estimate_example():
    """estimate package example (Yoshihara et al. 2013): 10 ovarian cancer Affymetrix arrays, log2 expression.
    The card takes linear-scale input, so layer 'tpm' holds 2**log2; ESTIMATE's ssGSEA ranks genes within each sample,
    so this monotone back-transform leaves the scores unchanged."""
    import anndata as ad
    res = _rscript("ref_data_estimate.R", {}, ("estimate",))
    expr = res["tables"]["expr"]
    samples = [str(c) for c in expr.columns]
    obs = pd.DataFrame({"sample": samples, "condition": "all"}, index=samples)
    a = ad.AnnData(np.power(2.0, expr.T.to_numpy(dtype=float)), obs=obs)
    a.var_names = expr.index.astype(str)
    a.layers["tpm"] = a.X.copy()
    return a


DATASETS["estimate_example"] = estimate_example
DATASET_R["estimate_example"] = ("estimate",)


XCELL = "https://raw.githubusercontent.com/dviraran/xCell/20e2919eefd37e15af35f29f4944e30697098a28/vignettes/"
XCELL_SHA = {"sdy420.rds": "f44f8014713e4cf4bcaf2c74f4d05deecfa70669042339560954ad1a61e7a6a0"}


def xcell_sdy420():
    """xCell vignette 'Validating xCell with CyTOF immunoprofilings': ImmPort SDY420, 104 PBMC Illumina arrays
    (log2 expression) with CyTOF cell fractions in uns['truth']. Layer 'tpm' holds 2**log2 for the card (xCell's
    ssGSEA ranks genes within each sample, so the back-transform leaves its scores unchanged)."""
    import anndata as ad
    f = _fetch("xcell_sdy420.rds", XCELL + "sdy420.rds", XCELL_SHA["sdy420.rds"])
    res = _rscript("ref_data_xcell.R", {"rds": str(f)})
    expr = res["tables"]["expr"]
    samples = [str(c) for c in expr.columns]
    obs = pd.DataFrame({"sample": samples, "condition": "all"}, index=samples)
    a = ad.AnnData(np.power(2.0, expr.T.to_numpy(dtype=float)), obs=obs)
    a.var_names = expr.index.astype(str)
    a.layers["tpm"] = a.X.copy()
    a.uns["truth"] = res["tables"]["fcs"]
    a.uns["xcell_rds"] = str(f)
    return a


DATASETS["xcell_sdy420"] = xcell_sdy420


MUSIC = "https://raw.githubusercontent.com/xuranw/MuSiC/0f8e5aa71d6fe76d346c913a823b9f1e6d6bb800/data/"
MUSIC_SHA = {"GSE50244bulkeset.rds": "f69d2da109da630e0654b736bbe5ddaa1bb834288901d087ffedf9b3165c2db3",
             "EMTABsce_healthy.rds": "83e28865bb11e322d198fb10a3486f3644f17a2c09ad16f327d88a43ed11e94e"}


def music_gse50244():
    """MuSiC tutorial 'Estimation of cell type proportions': GSE50244 bulk human islets (89 samples, read counts,
    HbA1c in obs) and the EMTAB-5061 healthy single-cell reference (1097 cells, 6 donors) in uns['_ref_reference']."""
    import tempfile

    import anndata as ad
    import scipy.io
    from scipy import sparse
    fb = _fetch("music_GSE50244bulkeset.rds", MUSIC + "GSE50244bulkeset.rds", MUSIC_SHA["GSE50244bulkeset.rds"])
    fs = _fetch("music_EMTABsce_healthy.rds", MUSIC + "EMTABsce_healthy.rds", MUSIC_SHA["EMTABsce_healthy.rds"])
    with tempfile.TemporaryDirectory(prefix="bioflow_music_") as tmp:
        mtx = str(Path(tmp) / "sc.mtx")
        res = _rscript("ref_data_music.R", {"bulk": str(fb), "sc": str(fs), "sc_mtx": mtx},
                       packages=("Biobase", "SingleCellExperiment"))
        sc = sparse.csr_matrix(scipy.io.mmread(mtx).T)
    bulk = res["tables"]["bulk"]
    pheno = res["tables"]["pheno"]
    samples = [str(c) for c in bulk.columns]
    obs = pd.DataFrame({"sample": samples, "condition": "all"}, index=samples)
    obs["hba1c"] = pd.to_numeric(pheno.reindex(samples)["hba1c"], errors="coerce").to_numpy()
    a = ad.AnnData(bulk.T.to_numpy(dtype=float), obs=obs)
    a.var_names = bulk.index.astype(str)
    a.layers["counts"] = a.X.copy()
    cells = res["tables"]["cells"]
    ref = ad.AnnData(sc, obs=pd.DataFrame({"cell_type": cells["cell_type"].astype(str).to_numpy(),
                                           "sample": cells["sample"].astype(str).to_numpy()},
                                          index=cells.index.astype(str)))
    ref.var_names = res["tables"]["genes"]["gene"].astype(str).to_numpy()
    ref.layers["counts"] = ref.X.copy()
    a.uns["_ref_reference"] = ref
    a.uns["music_files"] = {"bulk": str(fb), "sc": str(fs)}
    return a


DATASETS["music_gse50244"] = music_gse50244


BAYESPRISM = ("https://raw.githubusercontent.com/Danko-Lab/BayesPrism/19052052a6f30833b27e2148294459b0ba2f923e/"
              "tutorial.dat/tutorial.gbm.rdata")
BAYESPRISM_SHA = "6c2b00f86549e0b5803f4bc7d6f7f05ddd305db03d15002f554c01db3eda0708"
BAYESPRISM_N_BULK = 2   # the tutorial runs all 169 TCGA mixtures (46 min on 50 cores); two keep the check to minutes


def bayesprism_gbm():
    """BayesPrism tutorial data: the first BAYESPRISM_N_BULK TCGA GBM bulk mixtures (read counts, Ensembl IDs) and
    the GBM single-cell reference (23793 cells, cell types and cell states) in uns['_ref_reference']."""
    import tempfile

    import anndata as ad
    import scipy.io
    from scipy import sparse
    f = _fetch("bayesprism_tutorial.gbm.rdata", BAYESPRISM, BAYESPRISM_SHA)
    with tempfile.TemporaryDirectory(prefix="bioflow_bp_") as tmp:
        mtx = str(Path(tmp) / "sc.mtx")
        res = _rscript("ref_data_bayesprism.R", {"rdata": str(f), "n_bulk": BAYESPRISM_N_BULK, "sc_mtx": mtx})
        sc = sparse.csr_matrix(scipy.io.mmread(mtx))
    bulk = res["tables"]["bulk"]
    samples = [str(i) for i in bulk.index]
    a = ad.AnnData(bulk.to_numpy(dtype=float), obs=pd.DataFrame({"sample": samples, "condition": "all"},
                                                                 index=samples))
    a.var_names = [str(c) for c in bulk.columns]
    a.layers["counts"] = a.X.copy()
    cells = res["tables"]["cells"]
    ref = ad.AnnData(sc, obs=pd.DataFrame({"cell_type": cells["cell_type"].astype(str).to_numpy(),
                                           "cell_state": cells["cell_state"].astype(str).to_numpy()},
                                          index=cells.index.astype(str)))
    ref.var_names = res["tables"]["genes"]["gene"].astype(str).to_numpy()
    a.uns["_ref_reference"] = ref
    a.uns["bayesprism_files"] = {"rdata": str(f), "n_bulk": BAYESPRISM_N_BULK}
    return a


DATASETS["bayesprism_gbm"] = bayesprism_gbm


WGCNA_TUTORIAL = ("https://raw.githubusercontent.com/edo98811/WGCNA_official_documentation/"
                  "3869709d4b412cd927ffcbb4f5b62b8f7c33ba50/FemaleLiver-Data.zip")
WGCNA_TUTORIAL_SHA = "bd4c9d182e7a47bba1bf2a6eb94f4c47c30eab64e3f002520b3a8aaf5cf57d17"


def wgcna_female_liver():
    """WGCNA tutorial 'Network analysis of liver expression data in female mice' (Horvath lab; the lab's site is
    mirrored unchanged in github edo98811/WGCNA_official_documentation): step 01 as written, 134 samples x 3600
    probes in layer 'vst' and the 26 clinical traits in obs."""
    import zipfile

    import anndata as ad
    z = _fetch("wgcna_FemaleLiver-Data.zip", WGCNA_TUTORIAL, WGCNA_TUTORIAL_SHA)
    d = z.parent / "wgcna_FemaleLiver-Data"
    if not (d / "LiverFemale3600.csv").exists():
        with zipfile.ZipFile(z) as zf:
            zf.extractall(d)
    res = _rscript("ref_data_wgcna.R", {"dir": str(d)}, ("WGCNA",))
    expr, traits = res["tables"]["expr"], res["tables"]["traits"]
    samples = [str(s) for s in expr.index]
    obs = traits.reindex(expr.index).copy()
    obs.index = samples
    obs["sample"] = samples
    obs["condition"] = "all"
    a = ad.AnnData(expr.to_numpy(dtype=float), obs=obs)
    a.var_names = [str(c) for c in expr.columns]
    a.layers["vst"] = a.X.copy()   # the tutorial's log-scale array expression, in the layer the card reads
    a.uns["wgcna_files"] = {"dir": str(d)}
    a.uns["_ref_traits"] = [str(c) for c in traits.columns]
    return a


DATASETS["wgcna_female_liver"] = wgcna_female_liver


def _ml_example(which: str):
    import anndata as ad
    res = _rscript("ref_data_ml.R", {"which": which}, ("glmnet",) if which == "binomial" else ("pROC",))
    x, y = res["tables"]["x"], res["tables"]["y"]
    samples = [str(i) for i in x.index]
    obs = pd.DataFrame({"sample": samples, "condition": y.reindex(x.index)["y"].astype(str).to_numpy()},
                       index=samples)
    a = ad.AnnData(x.to_numpy(dtype=float), obs=obs)
    a.var_names = [str(c) for c in x.columns]
    a.layers["vst"] = a.X.copy()   # already on the scale the packages use; the card reads this layer
    return a


def glmnet_binomial():
    """glmnet's BinomialExample: 100 samples x 30 predictors (V1..V30), condition = y ('0' / '1')."""
    return _ml_example("binomial")


def proc_asah():
    """pROC's aSAH: 113 patients, condition = outcome (Good / Poor), markers s100b and ndka."""
    return _ml_example("asah")


DATASETS["glmnet_binomial"] = glmnet_binomial
DATASETS["proc_asah"] = proc_asah


def _pm_example(which: str):
    import anndata as ad
    res = _rscript("ref_data_pm.R", {"which": which}, ("glmnet",) if which == "cox" else ("survival",))
    x, obs = res["tables"]["x"], res["tables"]["obs"]
    obs.index = [str(i) for i in obs.index]
    x.index = [str(i) for i in x.index]
    a = ad.AnnData(x.reindex(obs.index).to_numpy(dtype=float), obs=obs)
    a.var_names = [str(c) for c in x.columns]
    if which == "cox":
        a.layers["vst"] = a.X.copy()
    if which == "pbc":
        a.uns["_ref_times"] = [float(t) for t in np.quantile(obs["time"], np.arange(0.2, 0.81, 0.1))]
    return a


def glmnet_cox():
    """glmnet's CoxExample: 1000 patients x 30 predictors (V1..V30), obs time / event."""
    return _pm_example("cox")


def survival_pbc():
    """survival's pbc, randomised patients, event = death; obs time / event / bili (timeROC help example)."""
    return _pm_example("pbc")


def survival_lung():
    """survival's lung with age and sex, event = death; obs time / event / age / sex."""
    return _pm_example("lung")


DATASETS["glmnet_cox"] = glmnet_cox
DATASETS["survival_pbc"] = survival_pbc
DATASETS["survival_lung"] = survival_lung


def survival_lung_features():
    """survival's lung, all 228 patients: X = age, ph.karno, wt.loss, meal.cal (NA kept), obs time / event / sex."""
    return _pm_example("lungx")


DATASETS["survival_lung_features"] = survival_lung_features


def _batch_example(which: str):
    import anndata as ad
    res = _rscript("ref_data_batch.R", {"which": which}, ("sva",) if which == "combatseq" else ("variancePartition",))
    x, obs = res["tables"]["x"], res["tables"]["obs"]
    x.index = [str(i) for i in x.index]
    obs.index = [str(i) for i in obs.index]
    lev = res["tables"].get("levels")
    if lev is not None:
        for v, d in lev.groupby("variable", sort=False):
            obs[v] = pd.Categorical(obs[v].astype(str), categories=d["level"].astype(str).tolist())
    a = ad.AnnData(x.reindex(obs.index).to_numpy(dtype=float), obs=obs)
    a.var_names = [str(c) for c in x.columns]
    if which == "combatseq":
        a.layers["counts"] = a.X.copy()
        a.layers["vst"] = np.log2(a.X + 1.0)   # only for the PCA / variance parts, not compared
    else:
        a.layers["vst"] = a.X.copy()
    return a


def combatseq_example():
    """sva ComBat_seq help example (seeded): 8 samples x 50 genes of counts, obs batch 1 / 2, condition 0 / 1."""
    return _batch_example("combatseq")


def varpart_example():
    """variancePartition varPartData: 100 samples x 200 genes (layer vst), obs Age, Individual, Tissue, Batch."""
    return _batch_example("varpart")


DATASETS["combatseq_example"] = combatseq_example
DATASETS["varpart_example"] = varpart_example


__all__ = ["DATASETS", "DATASET_R", "racle", "petitprez", "truth_long", "np"]


# ---------------------------------------------------------------- toy fixtures (verify-official paradigm gate, bench)
def wgcna_simulated():
    """WGCNA's own simulation tutorial (Simulated-01, simulateDatExpr5Modules, seed 1): 50 samples x 3000 genes in
    layer 'vst', var['truth'] = planted module colour ('grey' = background), obs condition = the binary trait y
    ('low' / 'high'), which the green module follows and the brown module opposes."""
    import anndata as ad
    res = _rscript("ref_data_wgcna_sim.R", {}, ("WGCNA",))
    expr = res["tables"]["expr"]
    y = res["tables"]["y"].reindex(expr.index)["y"].to_numpy()
    samples = [str(s) for s in expr.index]
    obs = pd.DataFrame({"sample": samples, "condition": np.where(y == 2, "high", "low")}, index=samples)
    a = ad.AnnData(expr.to_numpy(dtype=float), obs=obs)
    a.var_names = [str(c) for c in expr.columns]
    a.var["truth"] = res["tables"]["truth"].reindex(a.var_names)["module"].astype(str).to_numpy()
    a.layers["vst"] = a.X.copy()
    return a


def make_three_group(n_per_group: int = 4, n_background: int = 400, seed: int = 3, rescue: bool = True):
    """Control / Model / Drug raw counts. 20 genes up and 20 down by log2 2 in Model; in Drug the first 10 of each
    return to the control level (planted rescue, var['truth'] = rescued), the rest stay changed (not_rescued);
    rescue=False: Drug equals Model."""
    import anndata as ad
    rng = np.random.default_rng(seed)
    up = [f"Up{i + 1}" for i in range(20)]
    dn = [f"Down{i + 1}" for i in range(20)]
    genes = up + dn + [f"Gene{i + 1}" for i in range(n_background)]
    base = rng.lognormal(5.5, 1.0, len(genes))
    base[:40] = rng.lognormal(6.0, 0.3, 40)
    truth = np.array(["background"] * len(genes), dtype=object)
    rows, X = [], []
    for cond in ("Control", "Model", "Drug"):
        mu = base.copy()
        if cond != "Control":
            mu[:20] *= 4
            mu[20:40] /= 4
        if cond == "Drug" and rescue:
            mu[:10] = base[:10]
            mu[20:30] = base[20:30]
        for i in range(n_per_group):
            m = mu / mu.sum() * 3e6 * rng.lognormal(0, 0.15)
            r = 1 / 0.04
            X.append(rng.negative_binomial(r, r / (r + m)))
            rows.append({"sample": f"{cond}_{i + 1}", "condition": cond})
    truth[:10] = truth[20:30] = "rescued" if rescue else "not_rescued"
    truth[10:20] = truth[30:40] = "not_rescued"
    obs = pd.DataFrame(rows)
    obs.index = obs["sample"].to_numpy()
    a = ad.AnnData(np.asarray(X, dtype=float), obs=obs)
    a.var_names = genes
    a.var["truth"] = truth
    return a


def ml_toy(n_per_group: int = 20, n_genes: int = 40, n_markers: int = 4, shift: float = 1.5, seed: int = 7):
    """Two groups on a log scale: the first n_markers genes (var truth) shift by `shift` SD in group B, the rest
    are noise. The candidate list is every gene (uns ml_toy_genes), so selection runs without a DE table."""
    import anndata as ad
    rng = np.random.default_rng(seed)
    n = 2 * n_per_group
    X = rng.normal(8.0, 1.0, (n, n_genes))
    X[n_per_group:, :n_markers] += shift
    genes = [f"G{i + 1:02d}" for i in range(n_genes)]
    samples = [f"S{i + 1:02d}" for i in range(n)]
    obs = pd.DataFrame({"sample": samples, "condition": ["A"] * n_per_group + ["B"] * n_per_group}, index=samples)
    a = ad.AnnData(X.copy(), obs=obs, var=pd.DataFrame({"truth": [i < n_markers for i in range(n_genes)]},
                                                         index=genes))
    a.layers["vst"] = X
    a.uns["_ref_genes"] = genes
    return a


def pm_toy(n: int = 200, n_genes: int = 40, seed: int = 11, events: int | None = None):
    """Survival cohort on a log scale: G01, G02 raise the hazard, G03, G04 lower it (log HR +-0.7 per SD; var
    truth), the rest are noise; exponential event and censoring times. events=k keeps only the first k events
    (the rest censored), for the too-few-events trap."""
    import anndata as ad
    rng = np.random.default_rng(seed)
    Z = rng.normal(0.0, 1.0, (n, n_genes))
    lp = 0.7 * (Z[:, 0] + Z[:, 1] - Z[:, 2] - Z[:, 3])
    t_event = rng.exponential(1.0 / (0.1 * np.exp(lp)))
    t_cens = rng.exponential(1.0 / 0.05, n)
    time = np.minimum(t_event, t_cens)
    event = (t_event <= t_cens).astype(int)
    if events is not None:
        idx = np.flatnonzero(event)[events:]
        event[idx] = 0
    genes = [f"G{i + 1:02d}" for i in range(n_genes)]
    samples = [f"P{i + 1:03d}" for i in range(n)]
    obs = pd.DataFrame({"time": np.round(time, 4), "event": event,
                        "age": np.round(rng.normal(60, 10, n), 1)}, index=samples)
    a = ad.AnnData(8.0 + Z, obs=obs, var=pd.DataFrame({"truth": [i < 4 for i in range(n_genes)]}, index=genes))
    a.layers["vst"] = a.X.copy()
    a.uns["_ref_genes"] = genes
    return a


def batch_toy(n_per_cell: int = 3, seed: int = 5, n_background: int = 300):
    """Toy bulk counts with a real batch effect: 2 conditions x 2 batches x n_per_cell samples (balanced); batch B2
    multiplies every gene by one fixed factor exp(N(0, 0.5)) (the same for all B2 samples), on top of the planted
    IR genes of toydata.make_bulk. (make_bulk(batches=True) draws a new factor per sample, which is noise, not a
    batch.) Returns the bulk_qc_filter output (layers counts, vst)."""
    from . import methods, toydata
    a = toydata.make_bulk(n_per_group=2 * n_per_cell, n_background=n_background, seed=seed)
    rng = np.random.default_rng(seed + 100)
    shift = np.exp(rng.normal(0.0, 0.5, a.n_vars))
    batch = np.array([f"B{1 + (i % 2)}" for i in range(a.n_obs)])
    X = np.asarray(a.X, dtype=float)
    r = 1 / 0.04
    for i in np.flatnonzero(batch == "B2"):   # redraw B2 counts around the shifted means
        mu = X[i] * shift
        X[i] = rng.negative_binomial(r, r / (r + mu))
    a.X = X.astype(np.float32)
    a.obs["batch"] = pd.Categorical(batch)
    return methods.run("bulk_qc_filter", a, None)


def toy(name: str):
    """Toy fixtures named in verify.yaml that bioflow.verify_official._toy does not know."""
    from . import methods
    if name == "three_group":
        return methods.run("bulk_qc_filter", make_three_group(), None)
    if name == "empty":   # for cards that take an explicit gene list
        import anndata as ad
        return ad.AnnData(np.zeros((1, 1)))
    if name == "wgcna_toy":
        return wgcna_simulated()
    if name == "ml_toy":
        return ml_toy()
    if name == "pm_toy":
        return pm_toy()
    if name == "batch_toy":
        return batch_toy()
    if name == "survival_toy":
        from .bench_cases import _survival_toy
        return _survival_toy()
    if name == "immune_tpm":
        from .bench_cases_bulk import _immune_toy
        return _immune_toy(n=8)[0]
    if name == "bulk_filtered10":  # a cohort large enough for a rank test (bulk_wilcoxon)
        from . import toydata
        return methods.run("bulk_qc_filter", toydata.make_bulk(n_per_group=10, n_background=300), None)
    raise KeyError(f"unknown toy fixture {name}")


def stringdb_example():
    """STRINGdb vignette data diff_exp_example1 (human gene, pvalue, logFC) as a DE table in uns['bulk_de']."""
    import anndata as ad
    res = _rscript("ref_data_stringdb.R", {}, ("STRINGdb",))
    de = res["tables"]["de"].reset_index(drop=True)
    de["gene"] = de["gene"].astype(str)
    a = ad.AnnData(np.zeros((1, 1)))
    a.uns["bulk_de"] = de
    return a


DATASETS["stringdb_example"] = stringdb_example
DATASET_R["stringdb_example"] = ("STRINGdb",)


def ref_inputs(kind: str, ref: dict, a_in, out) -> dict:
    """What a reference script gets for the input kinds of these cards."""
    if kind == "card_genes":   # the gene list the card itself sent to its package
        return {"genes": pd.DataFrame({"gene": out.uns[ref.get("genes_from", "ppi")]["input_genes"]})}
    if kind == "values_sets":  # sample x gene values, sample sheet and the gene sets, as the help page built them
        sets = a_in.uns["_ref_gene_sets"]
        return {"values": pd.DataFrame(np.asarray(a_in.X, dtype=float), index=a_in.obs_names.astype(str),
                                       columns=a_in.var_names.astype(str)),
                "samples": a_in.obs[["condition"]].astype(str),
                "sets": pd.DataFrame([(k, g) for k, v in sets.items() for g in v], columns=["set", "gene"])}
    if kind == "de_sets":  # the DE table the card got and the gene sets, long
        sets = a_in.uns["_ref_gene_sets"]
        return {"de": a_in.uns["de"][[c for c in ("gene", "entrez", "log2FoldChange") if c in a_in.uns["de"]]],
                "sets": pd.DataFrame([(k, g) for k, v in sets.items() for g in v], columns=["set", "gene"])}
    if kind == "de_net":  # the ranking statistic and the very network the card used (bioflow's resource cache)
        from . import enrich
        net = enrich.to_net(ref["net"], ref.get("organism", "human"), weighted=True)
        de = a_in.uns["bulk_de"]
        net = enrich.match_case(net, de["gene"].astype(str))
        if "weight" not in net:
            net["weight"] = 1.0
        return {"de": de[["gene", "stat"]], "net": net[["source", "target", "weight"]]}
    if kind == "values_charoentong":  # samples x genes TPM the card got and the 28 published immune metagene sets
        from .enrich import charoentong_immune_sets
        X = a_in.layers["tpm"] if "tpm" in a_in.layers else a_in.X
        return {"values": pd.DataFrame(np.asarray(X, dtype=float), index=a_in.obs_names.astype(str),
                                       columns=a_in.var_names.astype(str)),
                "sets": charoentong_immune_sets()[["set", "gene"]]}
    if kind == "music_files":  # the tutorial's own files (pinned copies the dataset fetched)
        return {"files": a_in.uns["music_files"]}
    if kind == "bayesprism_files":
        return {"files": a_in.uns["bayesprism_files"]}
    if kind == "none":   # the reference script loads the package's own example data itself
        return {}
    if kind == "wgcna_files":
        return {"files": a_in.uns["wgcna_files"]}
    raise KeyError(f"unknown reference input {kind}")


# ---------------------------------------------------------------- known-answer gene sets for upstream regulators
HALLMARK = ("https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/h.all.v2024.1.Hs.symbols.gmt",
            "ee2463540042078bfa3f67828e1e223bb354446d9fbb4d22845866835ba5c772")
# MSigDB hallmark programs named after (or defined by) their regulator, with the TF family expected upstream
HALLMARK_TF = {
    "HALLMARK_INTERFERON_ALPHA_RESPONSE": ["STAT1", "STAT2", "IRF1", "IRF7", "IRF9", "IRF8", "IRF3"],
    "HALLMARK_E2F_TARGETS": ["E2F1", "E2F2", "E2F3", "E2F4", "E2F7", "E2F8", "TFDP1"],
    "HALLMARK_MYC_TARGETS_V1": ["MYC", "MAX", "MYCN", "MXI1"],
    "HALLMARK_CHOLESTEROL_HOMEOSTASIS": ["SREBF1", "SREBF2"],
    "HALLMARK_HYPOXIA": ["HIF1A", "EPAS1", "ARNT"],
    "HALLMARK_UNFOLDED_PROTEIN_RESPONSE": ["ATF4", "ATF6", "XBP1", "DDIT3", "ATF3"],
    "HALLMARK_P53_PATHWAY": ["TP53", "TP63", "TP73"],
}
# HOMER known-motif names start with the factor or family; the same programs as motif families
HALLMARK_MOTIF = {   # the regulator's own motif family only (no co-factor motifs such as NFY, SP1, ETS)
    "HALLMARK_INTERFERON_ALPHA_RESPONSE": ["ISRE", "IRF", "STAT1", "STAT2", "T1ISRE"],
    "HALLMARK_E2F_TARGETS": ["E2F", "TFDP"],
    "HALLMARK_MYC_TARGETS_V1": ["c-Myc", "Max", "n-Myc", "USF", "bHLHE40", "MNT", "E-box"],
    "HALLMARK_CHOLESTEROL_HOMEOSTASIS": ["SREBP", "SREBF"],
    "HALLMARK_HYPOXIA": ["HIF", "HRE", "ARNT"],
    "HALLMARK_UNFOLDED_PROTEIN_RESPONSE": ["ATF4", "Chop", "ATF6", "XBP1"],
    "HALLMARK_P53_PATHWAY": ["p53", "p63", "p73"],
}


def hallmark_tf():
    """MSigDB hallmark gene sets whose regulator is known (HALLMARK_TF), as uns['_ref_gene_sets']."""
    import anndata as ad
    f = _fetch("h.all.v2024.1.Hs.symbols.gmt", *HALLMARK)
    sets = {}
    for line in f.read_text(encoding="utf-8").splitlines():
        parts = line.split("\t")
        if parts[0] in HALLMARK_TF:
            sets[parts[0]] = [g for g in parts[2:] if g]
    a = ad.AnnData(np.zeros((1, 1)))
    a.uns["_ref_gene_sets"] = sets
    return a


DATASETS["hallmark_tf"] = hallmark_tf


def judge(ref: dict, a_in, out) -> list[tuple]:
    """Known-answer checks for references without an R script: (name, value, tol, op, message) per check."""
    kind = ref["judge"]
    if kind in ("chea3_hallmark", "homer_hallmark"):
        part = "chea3" if kind == "chea3_hallmark" else "homer"
        lib = ref.get("library", "Integrated--meanRank" if part == "chea3" else "HOMER known motifs")
        top = int(ref.get("top", 10))
        expected = HALLMARK_TF if part == "chea3" else HALLMARK_MOTIF
        res = out.uns["tf_regulators"]
        res = res[(res["part"] == part) & (res["library"] == lib)]
        hits, ranks = [], []
        for q, want in expected.items():
            t = res[res["query"] == q].sort_values("Rank")
            if t.empty:
                continue
            if part == "chea3":
                ok = t["TF"].astype(str).str.upper().isin([w.upper() for w in want])
            else:
                ok = t["TF"].astype(str).str.lower().str.startswith(tuple(w.lower() for w in want))
            best = int(t.loc[ok, "Rank"].min()) if ok.any() else 10 ** 6
            ranks.append(f"{q.removeprefix('HALLMARK_')}: {best if best < 10 ** 6 else '-'}")
            hits.append(best <= top)
        share = float(np.mean(hits)) if hits else 0.0
        return [(f"known_regulator_in_top{top}", share, ref.get("tol", 0.7), ">=",
                 f"{sum(hits)}/{len(hits)} hallmark programs have an expected {part} regulator in the top {top} "
                 f"(best rank: {'; '.join(ranks)})")]
    raise KeyError(f"unknown judge {kind}")


# ---------------------------------------------------------------- help-page / vignette examples for the enrichment cards
def _values_example(script: str, packages: tuple):
    """A sample x gene matrix, condition and gene sets built by the package's own example code (R)."""
    import anndata as ad
    res = _rscript(script, {}, packages)
    v = res["tables"]["values"]
    obs = res["tables"]["samples"].astype(str).loc[v.index.astype(str)]
    obs["sample"] = obs.index.astype(str)
    a = ad.AnnData(v.to_numpy(dtype=float), obs=obs)
    a.obs_names = v.index.astype(str)
    a.var_names = v.columns.astype(str)
    st = res["tables"]["sets"]
    a.uns["_ref_gene_sets"] = st.groupby("set")["gene"].apply(lambda x: [str(g) for g in x]).to_dict()
    return a


def limma_camera_example():
    """limma ?camera help-page example (1000 genes x 6 samples, set1 DE, set2 not; set.seed(2012) added)."""
    return _values_example("ref_data_limma_camera.R", ("limma",))


def gsva_quickstart():
    """GSVA vignette quick start (10000 genes x 30 samples, set.seed(123), set1 up by 2 in samples 16-30)."""
    return _values_example("ref_data_gsva_quickstart.R", ("GSVA",))


DATASETS["limma_camera_example"] = limma_camera_example
DATASET_R["limma_camera_example"] = ("limma",)
DATASETS["gsva_quickstart"] = gsva_quickstart
DATASET_R["gsva_quickstart"] = ("GSVA",)


def hallmark_sets() -> dict:
    """All 50 MSigDB hallmark sets (v2024.1, gene symbols), from the Broad's GMT (sha256-checked)."""
    f = _fetch("h.all.v2024.1.Hs.symbols.gmt", *HALLMARK)
    return {p[0]: [g for g in p[2:] if g] for p in (ln.split("\t") for ln in f.read_text(encoding="utf-8").splitlines())}


def dose_genelist():
    """DOSE::geneList (clusterProfiler book example) as a DE table (symbols; padj 0, the book filters on the fold
    change alone) with the MSigDB hallmark sets in uns['_ref_gene_sets']."""
    import anndata as ad
    res = _rscript("ref_data_dose_genelist.R", {}, ("DOSE", "clusterProfiler", "org.Hs.eg.db"))
    de = res["tables"]["de"].copy()
    de["padj"] = 0.0
    a = ad.AnnData(np.zeros((1, 1)))
    a.uns["de"] = de.reset_index(drop=True)
    a.uns["_ref_gene_sets"] = hallmark_sets()
    return a


DATASETS["dose_genelist"] = dose_genelist


def decoupler_bk():
    """decoupleR's bulk example (bk_data.rds): limma moderated t per gene, as uns['bulk_de']."""
    import anndata as ad
    res = _rscript("ref_data_decoupler_bk.R", {}, ("decoupleR",))
    a = ad.AnnData(np.zeros((1, 1)))
    a.uns["bulk_de"] = res["tables"]["de"].reset_index(drop=True)
    return a


DATASETS["decoupler_bk"] = decoupler_bk
DATASET_R["decoupler_bk"] = ("decoupleR",)
DATASET_R["dose_genelist"] = ("DOSE", "clusterProfiler", "org.Hs.eg.db")


def ours_table(kind: str, out) -> pd.DataFrame:
    """The card's result in the reference script's shape, for cards whose result is not one uns table."""
    if kind == "gsva_long":   # sample x set scores -> one row per set|sample
        sc = out.uns["sample_gsva_ssgsea"]["scores"]
        long = sc.rename_axis("sample").reset_index().melt(id_vars="sample", var_name="set", value_name="score")
        long.index = long["set"].astype(str) + "|" + long["sample"].astype(str)
        return long
    if kind == "gsva_de":
        return out.uns["sample_gsva_ssgsea"]["de"].set_index("pathway")
    if kind in ("tf_activity", "pathway_activity"):
        return out.uns[kind].set_index("source")
    if kind in ("ora_go", "ora_reactome"):
        return out.uns[kind].set_index("set")
    if kind == "ora_up":      # the up-regulated hits' table, one row per set
        t = out.uns["ora"]
        return t[t["direction"] == "up"].set_index("set")
    if kind in ("fractions_long", "bayesprism_long"):  # obsm fractions -> one row per sample|cell_type
        F = out.obsm["cell_fractions" if kind == "fractions_long" else "bayesprism_theta"]
        long = F.rename_axis("sample").reset_index().melt(id_vars="sample", var_name="cell_type",
                                                          value_name="fraction")
        long.index = long["sample"].astype(str) + "|" + long["cell_type"].astype(str)
        return long
    if kind == "combatseq_counts":
        M = pd.DataFrame(out.layers["counts_combatseq"], index=out.obs_names.astype(str),
                         columns=out.var_names.astype(str))
        long = M.T.stack()
        return pd.DataFrame({"count": long.to_numpy()}, index=[f"{g}|{s_}" for g, s_ in long.index])
    if kind == "batch_varpart":
        v = out.uns["batch_varpart"]
        v = v[v["data"] == "before"]
        return pd.DataFrame({"fraction": v["fraction"].to_numpy()},
                            index=(v["gene"].astype(str) + "|" + v["variable"].astype(str)).to_numpy())
    if kind == "pm_lasso":
        return out.uns[kind].set_index("gene")
    if kind == "survival_cox":
        return out.uns[kind].set_index("feature")
    if kind == "survival_km":
        k = out.uns[kind].reset_index(drop=True)
        k.index = [f"r{i + 1}" for i in range(len(k))]
        return k
    if kind in ("pm_cph", "pm_timeroc", "pm_nomogram_points", "pm_calibration"):
        t = out.uns[kind].reset_index(drop=True)
        t.index = [f"r{i + 1}" for i in range(len(t))]
        return t
    if kind in ("ml_lasso", "ml_rf", "ml_roc"):
        return out.uns[kind].set_index("gene")
    if kind == "wgcna_genes":
        return out.uns["wgcna_genes"].set_index("gene")
    if kind == "wgcna_module_trait":
        t = out.uns["wgcna_module_trait"]
        return t.set_index(t["module"].astype(str) + "|" + t["trait"].astype(str))
    if kind == "wgcna_membership":
        return out.uns["wgcna_membership"].set_index("gene")
    raise KeyError(f"unknown ours table {kind}")
