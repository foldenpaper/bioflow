"""KSEA kinase activity (Casado 2013; Wiredja et al. 2017) through the authors' R package KSEAapp (official.R)."""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

from bioflow import methods, provenance, rcall
from bioflow.figures import save_plot_data
from bioflow.project import table_path

_RES3 = {"SER": "S", "THR": "T", "TYR": "Y"}
_SITE_RE = re.compile(r"^([A-Za-z0-9.-]+?)[_:\-\s]([STY]\d+)$", re.I)
_MULTI_RES_RE = re.compile(r"[_:\-\s][STY]\d+", re.I)


def normalize_phosphosite(raw: str) -> str:
    """Normalize single-site strings (GENE_S123, GENE:Ser123, GENE-T308-p) -> GENE_S123."""
    s = str(raw).strip()
    s = re.sub(r"(?:-p|\(p\))$", "", s, flags=re.I).strip()
    s = re.sub(
        r"(?<=[_:\-\s])(ser|thr|tyr)(\d+)$",
        lambda m: _RES3[m.group(1).upper()] + m.group(2),
        s,
        flags=re.I,
    )
    if len(_MULTI_RES_RE.findall(s)) != 1:
        raise ValueError(f"site identifiers must name a single localized phosphosite (GENE_S123): {raw!r}")
    m = _SITE_RE.match(s)
    if not m:
        raise ValueError(f"site identifiers must have form GENE_S123: {raw!r}")
    gene, residue = m.group(1), m.group(2).upper()
    return f"{gene.upper()}_{residue}"


def _load_network(network) -> pd.DataFrame:
    from bioflow import library

    if isinstance(network, (str, Path)):
        s = str(network)
        if s.startswith(("library:", "lib:")):
            loaded = library.load_genesets(s)
            return pd.DataFrame(
                [(k, site) for k, sites in loaded.items() for site in sites],
                columns=["kinase", "site"],
            )
        p = Path(network)
        if not p.is_file():
            raise ValueError(f"kinase-substrate network file not found: {p}")
        provenance.note_input(p)
        if p.suffix.lower() == ".gmt":
            loaded = library.parse_geneset_file(p)
            return pd.DataFrame(
                [(k, site) for k, sites in loaded.items() for site in sites],
                columns=["kinase", "site"],
            )
        sep = "\t" if p.suffix.lower() in (".tsv", ".txt") else ","
        network = pd.read_csv(p, sep=sep)
    if isinstance(network, dict):
        return pd.DataFrame(
            [(k, site) for k, sites in network.items() for site in sites],
            columns=["kinase", "site"],
        )
    if isinstance(network, pd.DataFrame):
        cols = set(network.columns)
        if {"kinase", "site"} <= cols:
            return network[["kinase", "site"]].copy()
        if {"kinase", "substrate_site"} <= cols:
            return network[["kinase", "substrate_site"]].rename(columns={"substrate_site": "site"}).copy()
        if {"source", "target"} <= cols:
            return network[["source", "target"]].rename(columns={"source": "kinase", "target": "site"}).copy()
    raise ValueError("provide a kinase-to-phosphosite network (dict, DataFrame, GMT/CSV/TSV, or library:<id>)")


def run(
    adata,
    project=None,
    network=None,
    de_key: str = "de",
    site_key: str = "site",
    min_substrates: int = 1,
    top: int = 15,
    **params,
):
    if min_substrates < 1:
        raise ValueError("min_substrates must be >= 1")
    raw_de = adata.uns.get(de_key)
    if raw_de is None or not isinstance(raw_de, pd.DataFrame) or raw_de.empty:
        raise ValueError(f"uns[{de_key!r}] must hold a non-empty phosphosite DE table")
    rep_cols = ["n_samples_treated", "n_samples_reference"]
    if set(rep_cols) <= set(raw_de.columns):
        reps = raw_de[rep_cols].apply(pd.to_numeric, errors="coerce")
        if not reps.ge(2).all().all():
            raise ValueError("KSEA requires at least two biological replicates per group")

    col = site_key if site_key in raw_de.columns else ("gene" if "gene" in raw_de.columns else None)
    if col is None or "log2FoldChange" not in raw_de.columns:
        raise ValueError("phosphosite DE table needs site (or gene) and log2FoldChange columns")

    net_raw = _load_network(network).dropna(subset=["kinase", "site"]).copy()
    if net_raw.empty:
        raise ValueError("provide a non-empty kinase-to-phosphosite network")

    de = raw_de[[col, "log2FoldChange"]].rename(columns={col: "raw_site"}).dropna().copy()
    de["log2FoldChange"] = pd.to_numeric(de["log2FoldChange"], errors="coerce")
    if de.empty or not np.isfinite(de["log2FoldChange"].to_numpy(dtype=float)).all():
        raise ValueError("expected finite log2FoldChange values for measured phosphosites")
    de["site"] = [normalize_phosphosite(s) for s in de["raw_site"]]
    if de["site"].duplicated().any():
        raise ValueError("expected distinct measured phosphosites after site normalization")
    if len(de) < 3:
        raise ValueError("KSEA requires at least three measured phosphosites to estimate background SD")

    x = de.set_index("site")["log2FoldChange"].astype(float)
    mean_p = float(x.mean())
    sd_p = float(x.std(ddof=1))
    if not np.isfinite(sd_p) or sd_p <= 0:
        raise ValueError("expected variable finite effects across measured phosphosites")

    net_raw["kinase"] = net_raw["kinase"].astype(str).str.strip()
    net_raw["site"] = [normalize_phosphosite(s) for s in net_raw["site"]]
    net = net_raw[net_raw["kinase"] != ""].drop_duplicates(["kinase", "site"])
    net = net[net["site"].isin(x.index)]
    if net.empty:
        raise ValueError("no kinase substrates overlap measured phosphosites")

    px = pd.DataFrame({"gene": [i.split("_")[0] for i in x.index], "residue": [i.split("_")[1] for i in x.index],
                       "lfc": x.to_numpy(dtype=float)})
    net_in = pd.DataFrame({"kinase": net["kinase"].to_numpy(), "gene": [i.split("_")[0] for i in net["site"]],
                           "residue": [i.split("_")[1] for i in net["site"]]})
    res = rcall.call(methods.get("phospho_ksea"), {"net": net_in, "px": px}, {})
    sc = res["tables"]["scores"]
    sc = sc[sc["m"] >= int(min_substrates)]
    if sc.empty:
        raise ValueError(f"no kinases have >= {min_substrates} measured substrates")
    subs = net.groupby("kinase")["site"].apply(lambda v: ";".join(sorted(set(v))))
    scores = pd.DataFrame({
        "kinase": sc["kinase"].astype(str).to_numpy(),
        "n_substrates": sc["m"].astype(int).to_numpy(),
        "mean_substrate_lfc": sc["mS"].to_numpy(dtype=float),
        "enrichment": sc["mS"].to_numpy(dtype=float) - mean_p,
        "score": sc["z.score"].to_numpy(dtype=float),
        "pvalue": sc["p.value"].to_numpy(dtype=float),   # KSEAapp: one-sided pnorm(-|z|)
        "padj": sc["FDR"].to_numpy(dtype=float),          # KSEAapp: p.adjust(method = "fdr")
    })
    scores["term"] = scores["kinase"]
    scores["set"] = scores["kinase"]
    scores["substrates"] = scores["kinase"].map(subs).fillna("")
    scores = (
        scores.assign(_abs=-scores["score"].abs())
        .sort_values(["padj", "pvalue", "_abs"])
        .drop(columns="_abs")
        .reset_index(drop=True)
    )
    cols_order = [
        "kinase",
        "term",
        "set",
        "n_substrates",
        "mean_substrate_lfc",
        "enrichment",
        "score",
        "pvalue",
        "padj",
        "substrates",
    ]
    scores = scores[cols_order]
    adata.uns["ksea"] = scores
    if project is not None:
        scores.to_csv(table_path(project, "phospho_ksea"), index=False)
        save_plot_data(scores.head(int(top))[["kinase", "term", "score", "padj"]], project, "phospho_ksea")
    return adata
