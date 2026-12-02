"""Small synthetic datasets with known ground truth, used to verify method cards.

Everything is generated from a seed, so no download is needed and tests are exact
about what the pipeline must recover:

- sc: 6 mouse liver samples (3 Sham, 3 IR), 5 cell types with marker genes,
  a few low-quality cells and planted IR effects (see TRUTH).
- spatial: a Visium-like hex grid with a pericentral and a periportal domain.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

CELL_TYPES = {
    "Hepatocyte": ["Alb", "Apoa1", "Cyp2e1", "Ttr", "Serpina1a"],
    "Kupffer": ["Clec4f", "Vsig4", "Marco", "Cd5l", "C1qa"],
    "LSEC": ["Clec4g", "Stab2", "Fcgr2b", "Kdr", "Pecam1"],
    "Stellate": ["Dcn", "Lrat", "Pdgfrb", "Reln", "Colec11"],
    "Neutrophil": ["S100a8", "S100a9", "Csf3r", "Retnlg", "Ly6g"],
}
# planted condition effects: (cell type, gene) -> log2 fold change IR vs Sham
TRUTH = {
    ("Kupffer", "Cxcl2"): 2.5,
    ("Kupffer", "Hmox1"): 2.0,
    ("Hepatocyte", "Mt2"): 2.0,
    ("Hepatocyte", "Cyp7a1"): -2.0,
}
ZONATION = {"pericentral": ["Glul", "Cyp2e1", "Oat", "Lect2"],
            "periportal": ["Cyp2f2", "Hal", "Sds", "Pck1"]}


def _genes(n_background: int) -> list[str]:
    named = sorted({g for gs in CELL_TYPES.values() for g in gs}
                   | {g for _, g in TRUTH} | {g for gs in ZONATION.values() for g in gs})
    return named + ["mt-Co1", "mt-Nd1", "mt-Atp6"] + [f"Gene{i:04d}" for i in range(n_background)]


def make_sc(cells_per_sample: int = 300, n_background: int = 400, seed: int = 0, effect: float = 1.0):
    """Return an AnnData with raw counts, obs: sample, condition, true_cell_type.

    effect scales the planted IR log2 fold changes (0 = no condition effect, a null dataset)."""
    import anndata as ad

    rng = np.random.default_rng(seed)
    genes = _genes(n_background)
    gidx = {g: i for i, g in enumerate(genes)}
    base = rng.gamma(0.6, 0.6, len(genes))  # background expression per gene
    props = np.array([0.35, 0.2, 0.2, 0.15, 0.10])
    types = list(CELL_TYPES)
    samples = [("Sham_1", "Sham"), ("Sham_2", "Sham"), ("Sham_3", "Sham"),
               ("IR_1", "IR"), ("IR_2", "IR"), ("IR_3", "IR")]
    X, obs = [], []
    for s, cond in samples:
        sample_eff = rng.normal(0, 0.15, len(genes))  # donor-level noise
        labels = rng.choice(len(types), cells_per_sample, p=props)
        for ci in labels:
            ct = types[ci]
            mu = base * np.exp(sample_eff)
            for g in CELL_TYPES[ct]:
                mu[gidx[g]] += 25
            for (tct, g), lfc in TRUTH.items():
                if tct == ct:
                    mu[gidx[g]] += 6.0
                    if cond == "IR":
                        mu[gidx[g]] *= 2 ** (lfc * effect)
            for g in ("mt-Co1", "mt-Nd1", "mt-Atp6"):
                mu[gidx[g]] = 1.0
            depth = rng.lognormal(0, 0.25)
            X.append(rng.poisson(mu * depth))
            obs.append((s, cond, ct))
    X = np.asarray(X, dtype=np.float32)
    obs = pd.DataFrame(obs, columns=["sample", "condition", "true_cell_type"])
    # low-quality cells: few counts and high mitochondrial fraction
    bad = rng.choice(len(obs), 40, replace=False)
    X[bad] = np.floor(X[bad] * 0.08)
    for g in ("mt-Co1", "mt-Nd1", "mt-Atp6"):
        X[bad, gidx[g]] = rng.poisson(40, len(bad))
    obs["is_planted_low_quality"] = False
    obs.loc[bad, "is_planted_low_quality"] = True
    obs.index = [f"cell{i:05d}" for i in range(len(obs))]
    for c in ("sample", "condition", "true_cell_type"):
        obs[c] = obs[c].astype("category")
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))


def make_spatial(n_rows: int = 30, n_cols: int = 30, n_background: int = 300, seed: int = 1):
    """Visium-like hex grid. Left half pericentral, right half periportal (obs['true_domain'])."""
    import anndata as ad

    rng = np.random.default_rng(seed)
    genes = _genes(n_background)
    gidx = {g: i for i, g in enumerate(genes)}
    base = rng.gamma(0.8, 0.8, len(genes))
    coords, X, dom = [], [], []
    for r in range(n_rows):
        for c in range(n_cols):
            x, y = c + 0.5 * (r % 2), r * np.sqrt(3) / 2
            d = "pericentral" if c < n_cols / 2 else "periportal"
            mu = base.copy()
            for g in CELL_TYPES["Hepatocyte"]:
                mu[gidx[g]] += 20
            for g in ZONATION[d]:
                mu[gidx[g]] += 15
            X.append(rng.poisson(mu * rng.lognormal(0, 0.2)))
            coords.append((x, y))
            dom.append(d)
    obs = pd.DataFrame({"sample": "Section_1", "true_domain": pd.Categorical(dom)},
                       index=[f"spot{i:04d}" for i in range(len(dom))])
    a = ad.AnnData(X=np.asarray(X, dtype=np.float32), obs=obs, var=pd.DataFrame(index=genes))
    a.obsm["spatial"] = np.asarray(coords, dtype=float)
    return a


# ---------------------------------------------------------------- bulk RNA-seq
# planted bulk effects: genes up / down in IR, and a gene set that moves with them
BULK_UP = [f"Gene{i:04d}" for i in range(0, 30)]
BULK_DOWN = [f"Gene{i:04d}" for i in range(30, 60)]
BULK_LFC = 1.5
BULK_SETS = {"IR_RESPONSE": BULK_UP[:25] + [f"Gene{i:04d}" for i in range(200, 205)],
             "IR_REPRESSED": BULK_DOWN[:25] + [f"Gene{i:04d}" for i in range(205, 210)],
             "RANDOM_SET": [f"Gene{i:04d}" for i in range(300, 330)]}
# a TF whose targets are the up genes (positive weights) and a few down genes (negative)
BULK_NET = {"TF_IR": {**{g: 1.0 for g in BULK_UP[:20]}, **{g: -1.0 for g in BULK_DOWN[:10]}},
            "TF_NULL": {f"Gene{i:04d}": 1.0 for i in range(330, 360)}}
# mean cell-type fractions per condition (the bulk deconvolution truth)
BULK_PROPS = {"Sham": [0.55, 0.15, 0.15, 0.10, 0.05], "IR": [0.40, 0.15, 0.15, 0.08, 0.22]}


def cell_type_profiles(n_background: int = 400, seed: int = 0) -> pd.DataFrame:
    """Expected expression per cell type (genes x cell types), the same model make_sc samples from."""
    rng = np.random.default_rng(seed)
    genes = _genes(n_background)
    gidx = {g: i for i, g in enumerate(genes)}
    base = rng.gamma(0.6, 0.6, len(genes))
    prof = {}
    for ct, markers in CELL_TYPES.items():
        mu = base.copy()
        for g in markers:
            mu[gidx[g]] += 25
        for (tct, g), _ in TRUTH.items():  # baseline (Sham) level of the planted sc genes
            if tct == ct:
                mu[gidx[g]] += 6.0
        for g in ("mt-Co1", "mt-Nd1", "mt-Atp6"):
            mu[gidx[g]] = 1.0
        prof[ct] = mu
    return pd.DataFrame(prof, index=genes)


def make_bulk(n_per_group: int = 4, n_background: int = 400, depth: float = 2e6,
              dispersion: float = 0.04, outlier: bool = False, batches: bool = False, seed: int = 2,
              lfc: float = BULK_LFC, same_composition: bool = False):
    """Bulk RNA-seq counts (samples x genes) with planted truth.

    - each sample is a mixture of the toy cell types with fractions around BULK_PROPS
      (obs columns frac_<cell type> hold the truth);
    - BULK_UP / BULK_DOWN change by lfc (log2, default BULK_LFC; 0 = null data) in IR on top of the mixture;
    - same_composition=True draws both groups around the Sham fractions (with lfc=0: a true null);
    - outlier=True adds one Sham sample whose profile is scrambled (obs is_planted_outlier);
    - batches=True splits samples into two batches balanced over condition, batch 2 shifted.
    Negative-binomial noise with the given dispersion (biological variation between animals).
    """
    import anndata as ad

    rng = np.random.default_rng(seed)
    prof = cell_type_profiles(n_background)
    genes = list(prof.index)
    gidx = {g: i for i, g in enumerate(genes)}
    shape = prof.values / prof.values.sum(axis=0)  # per cell type, fraction of its mRNA per gene
    rows, X = [], []
    for cond in ("Sham", "IR"):
        for i in range(n_per_group):
            p = rng.dirichlet(np.asarray(BULK_PROPS["Sham" if same_composition else cond]) * 200)
            mu = shape @ p
            for g in BULK_UP + BULK_DOWN:  # planted genes at a testable level (~300 counts)
                mu[gidx[g]] += 1.5e-4
            if cond == "IR":
                for g in BULK_UP:
                    mu[gidx[g]] *= 2 ** lfc
                for g in BULK_DOWN:
                    mu[gidx[g]] /= 2 ** lfc
            batch = f"B{1 + i % 2}" if batches else "B1"
            if batch == "B2":
                mu = mu * np.exp(rng.normal(0, 0.4, len(mu)))
            mu = mu / mu.sum() * depth * rng.lognormal(0, 0.2)
            r = 1 / dispersion
            X.append(rng.negative_binomial(r, r / (r + mu)))
            rows.append({"sample": f"{cond}_{i + 1}", "condition": cond, "batch": batch,
                         **{f"frac_{ct}": float(v) for ct, v in zip(CELL_TYPES, p)}})
    obs = pd.DataFrame(rows)
    obs["is_planted_outlier"] = False
    if outlier:
        x = np.asarray(X[0], dtype=float)
        X[0] = rng.permutation(x).astype(int)
        obs.loc[0, "is_planted_outlier"] = True
    obs.index = obs["sample"].values
    for c in ("condition", "batch"):
        obs[c] = obs[c].astype("category")
    return ad.AnnData(X=np.asarray(X, dtype=np.float32), obs=obs, var=pd.DataFrame(index=genes))


# ---------------------------------------------------------------- proteomics / metabolomics
PROT_UP = [f"Gene{i:04d}" for i in range(0, 25)]
PROT_DOWN = [f"Gene{i:04d}" for i in range(25, 50)]
OMICS_LFC = 1.5
METAB_SETS = {"Purine metabolism": [f"M{i:03d}" for i in range(0, 15)] + [f"M{i:03d}" for i in range(100, 105)],
              "Bile acid biosynthesis": [f"M{i:03d}" for i in range(150, 170)],
              "Random pathway": [f"M{i:03d}" for i in range(200, 220)]}
METAB_UP = [f"M{i:03d}" for i in range(0, 15)]
METAB_DOWN = [f"M{i:03d}" for i in range(15, 30)]
METAB_UNSTABLE = [f"M{i:03d}" for i in range(280, 300)]  # high RSD in pooled QC injections


def make_proteomics(n_per_group: int = 4, n_features: int = 1200, seed: int = 4, raw: bool = True,
                    lfc: float = OMICS_LFC):
    """Label-free protein intensities (samples x proteins) with planted truth.

    log2 abundance ~ N(24, 2) per protein; PROT_UP / PROT_DOWN shift by OMICS_LFC in IR; each sample
    has a loading offset (median normalization must remove it); values below a per-sample detection
    limit go missing (MNAR) plus 1 % at random (MCAR). raw=True returns linear intensities with 0 for
    missing, like MaxQuant LFQ columns."""
    import anndata as ad

    rng = np.random.default_rng(seed)
    feats = [f"Gene{i:04d}" for i in range(n_features)]
    mu = rng.normal(24, 2, n_features)
    rows, X = [], []
    for cond in ("Sham", "IR"):
        for i in range(n_per_group):
            v = mu + rng.normal(0, 0.25, n_features) + rng.normal(0, 0.6)  # biology + loading
            if cond == "IR":
                v[:25] += lfc
                v[25:50] -= lfc
            limit = np.quantile(v, 0.12) + rng.normal(0, 0.2)
            miss = (v < limit) & (rng.random(n_features) < 0.8) | (rng.random(n_features) < 0.01)
            v[miss] = np.nan
            X.append(v)
            rows.append({"sample": f"{cond}_{i + 1}", "condition": cond})
    X = np.asarray(X)
    if raw:
        X = np.where(np.isnan(X), 0.0, 2 ** X)
    obs = pd.DataFrame(rows)
    obs.index = obs["sample"].values
    obs["condition"] = obs["condition"].astype("category")
    return ad.AnnData(X=X.astype(np.float64), obs=obs, var=pd.DataFrame(index=feats))


def make_metabolomics(n_per_group: int = 6, n_features: int = 300, n_qc: int = 4, seed: int = 6):
    """LC-MS peak areas (samples x metabolites): dilution per sample (PQN must remove it), pooled QC
    injections (obs sample_type 'QC') in which METAB_UNSTABLE vary a lot, planted METAB_UP/DOWN, MNAR."""
    import anndata as ad

    rng = np.random.default_rng(seed)
    feats = [f"M{i:03d}" for i in range(n_features)]
    mu = rng.normal(14, 2, n_features)
    unstable = np.isin(feats, METAB_UNSTABLE)
    rows, X = [], []
    groups = [("Sham", "Sample")] * n_per_group + [("IR", "Sample")] * n_per_group + [("QC", "QC")] * n_qc
    counter = {}
    for cond, kind in groups:
        counter[cond] = counter.get(cond, 0) + 1
        v = mu + rng.normal(0, 0.3, n_features)
        if cond == "IR":
            v[:15] += OMICS_LFC
            v[15:30] -= OMICS_LFC
        if cond == "QC":  # pooled: average of both groups
            v[:15] += OMICS_LFC / 2
            v[15:30] -= OMICS_LFC / 2
        v = v + np.where(unstable, rng.normal(0, 1.2, n_features), rng.normal(0, 0.05, n_features))
        v = v + np.log2(rng.uniform(0.5, 2.0))  # dilution
        limit = np.quantile(v, 0.05)
        v[(v < limit) & (rng.random(n_features) < 0.7)] = np.nan
        X.append(np.where(np.isnan(v), np.nan, 2 ** v))
        rows.append({"sample": f"{cond}_{counter[cond]}", "condition": cond, "sample_type": kind})
    obs = pd.DataFrame(rows)
    obs.index = obs["sample"].values
    for c in ("condition", "sample_type"):
        obs[c] = obs[c].astype("category")
    return ad.AnnData(X=np.asarray(X, dtype=np.float64), obs=obs, var=pd.DataFrame(index=feats))


def make_multiomics(seed: int = 42):
    """Matched biological samples and three assays with shared latent sample variation."""
    import anndata as ad

    rng = np.random.default_rng(seed)
    obs = pd.DataFrame({"condition": ["A"] * 12 + ["B"] * 12}, index=[f"S{i:02}" for i in range(24)])
    latent = rng.normal(size=(24, 2))
    result = {}
    for name in ("RNA", "Proteomics", "Metabolomics"):
        weights = rng.normal(size=(2, 60))
        effects = np.tile([2.0, -2.0, 2.0, -2.0], 15)
        if name == "Proteomics":
            effects[2::4] *= -1
            effects[3::4] *= -1
        X = latent @ weights + rng.normal(0, 0.15, (24, 60)) + obs["condition"].eq("B").to_numpy()[:, None] * effects
        a = ad.AnnData(X, obs=obs.copy(), var=pd.DataFrame(index=[f"G{i}" for i in range(60)]))
        a.obsm["latent"] = latent.copy()
        a.uns["contrast"] = {"treated": "B", "reference": "A"}
        a.uns["de"] = pd.DataFrame(
            {
                "gene": a.var_names,
                "log2FoldChange": X[12:].mean(0) - X[:12].mean(0),
                "n_samples_reference": 12,
                "n_samples_treated": 12,
            }
        )
        result[name] = a
    return result

