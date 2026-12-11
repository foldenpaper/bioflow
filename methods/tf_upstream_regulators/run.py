"""Upstream transcription factors of a DE gene list.

Parts:
- chea3: ChEA3 (Keenan et al. 2019) through its official REST API (maayanlab.cloud/chea3/api/enrich/, the only
  interface the authors provide; there is no package). Results of every library come back; the integrated
  meanRank list is the authors' recommended ranking.
- homer: HOMER findMotifs.pl (Heinz et al. 2010) known-motif enrichment in the promoters of the genes (default
  -start -400 -end 100, -nomotif), against HOMER's promoter background or the tested genes. Needs the HOMER
  install and the organism's promoter package (configureHomer.pl -install human-p / mouse-p); off by default.
Up- and down-regulated genes go in as separate queries (direction="split", the default) because their regulators differ.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

from bioflow import methods
from bioflow.species import guess_species

DEFAULTS = dict(
    genes=None,                # explicit list (one query) or {name: list} (several); None: DE genes from uns[de_key]
    de_key="bulk_de",
    alpha=0.05,
    lfc_cut=1.0,
    max_genes=500,             # most significant first, per direction
    direction="split",         # split: up and down separately; all: one query
    species="auto",
    parts=None,
    chea3_url="https://maayanlab.cloud/chea3/api/enrich/",
    chea3_library="Integrated--meanRank",
    top_n=20,
    homer_bin=None,            # directory with findMotifs.pl; None: PATH or BIOFLOW_HOMER
    homer_start=-400,
    homer_end=100,
    homer_len="8,10,12",
    homer_background="promoters",   # promoters (HOMER default) | tested (every gene in the DE table)
    homer_denovo=False,
    n_cpus=None,
)


def _queries(adata, p) -> dict[str, list[str]]:
    if isinstance(p["genes"], dict):   # several named queries
        return {str(k): [str(g) for g in v] for k, v in p["genes"].items()}
    if p["genes"] is not None:
        return {"genes": [str(g) for g in p["genes"]]}
    de = adata.uns.get(p["de_key"])
    if de is None:
        raise ValueError(f"tf_upstream_regulators needs genes=[...] or a DE table in uns['{p['de_key']}']")
    de = de.dropna(subset=["padj"])
    lfc = "log2FoldChange" if "log2FoldChange" in de else "logFC"
    sig = de[(de["padj"] < p["alpha"]) & (de[lfc].abs() >= p["lfc_cut"])].sort_values("padj")
    if p["direction"] == "all":
        return {"all": sig["gene"].astype(str).head(p["max_genes"]).tolist()}
    return {"up": sig.loc[sig[lfc] > 0, "gene"].astype(str).head(p["max_genes"]).tolist(),
            "down": sig.loc[sig[lfc] < 0, "gene"].astype(str).head(p["max_genes"]).tolist()}


def chea3(genes: list[str], name: str, url: str, timeout: int = 300) -> dict[str, pd.DataFrame]:
    """One ChEA3 query; every library as a DataFrame (Rank, TF, Score, Overlapping_Genes, ...)."""
    import requests
    r = requests.post(url, json={"query_name": name, "gene_set": genes}, timeout=timeout)
    r.raise_for_status()
    out = {}
    for lib, rows in r.json().items():
        t = pd.DataFrame(rows)
        if t.empty:
            continue
        for c in ("Rank", "Score", "FET p-value", "FDR", "Odds Ratio"):  # Score: integrated libraries only
            t[c] = pd.to_numeric(t[c], errors="coerce") if c in t else float("nan")
        out[lib] = t
    return out


def homer_known(genes: list[str], organism: str, p: dict, background: list[str] | None = None) -> pd.DataFrame:
    """findMotifs.pl known-motif results (knownResults.txt) for the promoters of `genes`."""
    homer = p["homer_bin"] or os.environ.get("BIOFLOW_HOMER")
    exe = shutil.which("findMotifs.pl", path=str(Path(homer)) if homer else None) or \
        (str(Path(homer) / "findMotifs.pl") if homer and (Path(homer) / "findMotifs.pl").exists() else None)
    if not exe:
        raise RuntimeError("homer part: findMotifs.pl not found; install HOMER (configureHomer.pl -install homer "
                           f"{organism}-p) and set homer_bin or BIOFLOW_HOMER to its bin directory")
    with tempfile.TemporaryDirectory(prefix="bioflow_homer_") as tmp:
        t = Path(tmp)
        (t / "genes.txt").write_text("\n".join(genes) + "\n", encoding="utf-8")
        cmd = [exe, str(t / "genes.txt"), organism, str(t / "out"), "-start", str(p["homer_start"]),
               "-end", str(p["homer_end"]), "-len", str(p["homer_len"]), "-p", str(int(p["n_cpus"] or 1))]
        if not p["homer_denovo"]:
            cmd.append("-nomotif")
        if background:
            (t / "bg.txt").write_text("\n".join(background) + "\n", encoding="utf-8")
            cmd += ["-bg", str(t / "bg.txt")]
        env = dict(os.environ)
        env["PATH"] = str(Path(exe).parent) + os.pathsep + env.get("PATH", "")
        r = subprocess.run(cmd, capture_output=True, text=True, env=env)
        kr = t / "out" / "knownResults.txt"
        if r.returncode or not kr.exists():
            raise RuntimeError("findMotifs.pl failed:\n" + (r.stderr or r.stdout)[-2000:])
        res = pd.read_csv(kr, sep="\t")
    res.columns = [c.split("(")[0].strip() for c in res.columns]
    res["Rank"] = range(1, len(res) + 1)
    return res


def run(adata, project=None, **params):
    from bioflow.methods import default_n_cpus
    p = {**DEFAULTS, **params}
    p["n_cpus"] = default_n_cpus(p["n_cpus"])
    card = methods.get("tf_upstream_regulators")
    on = methods.parts_enabled(card, p["parts"])
    qs = {k: v for k, v in _queries(adata, p).items() if len(v) >= 5}
    if not qs:
        raise ValueError("tf_upstream_regulators: fewer than 5 genes in every query; nothing to test")
    allg = sorted({g for v in qs.values() for g in v})
    sp = guess_species(allg) if p["species"] == "auto" else p["species"]
    rows, info = [], {"parts": on, "species": sp, "queries": {k: len(v) for k, v in qs.items()}}
    if "chea3" in on:
        for q, genes in qs.items():
            # ChEA3 libraries are human; mouse symbols are sent upper-cased (one-to-one orthologs mostly share them)
            sent = [g.upper() for g in genes] if sp != "human" else genes
            libs = chea3(sent, q, p["chea3_url"])
            for lib, t in libs.items():
                t = t.assign(part="chea3", query=q, library=lib)
                rows.append(t.rename(columns={"Overlapping_Genes": "overlap_genes", "FET p-value": "pvalue",
                                              "FDR": "qvalue"})[
                    ["part", "query", "library", "Rank", "TF", "Score", "pvalue", "qvalue", "overlap_genes"]])
        info["chea3_url"] = p["chea3_url"]
    if "homer" in on:
        org = {"human": "human", "mouse": "mouse"}.get(sp, sp)
        bg = None
        if p["homer_background"] == "tested" and p["genes"] is None and p["de_key"] in adata.uns:
            bg = adata.uns[p["de_key"]].dropna(subset=["padj"])["gene"].astype(str).tolist()
        for q, genes in qs.items():
            k = homer_known(genes, org, p, bg)
            k = k.rename(columns={"Motif Name": "TF", "P-value": "pvalue", "q-value": "qvalue"})
            k["TF"] = k["TF"].astype(str).str.split("/").str[0]
            keep = ["Rank", "TF", "pvalue", "qvalue"] + [c for c in ("Log P-value", "% of Target Sequences with Motif",
                                                                   "% of Background Sequences with Motif") if c in k]
            rows.append(k[keep].assign(part="homer", query=q, library="HOMER known motifs"))
        info.update(homer_start=p["homer_start"], homer_end=p["homer_end"], homer_background=p["homer_background"])
    res = pd.concat(rows, ignore_index=True)
    top = res[(res["library"].isin([p["chea3_library"], "HOMER known motifs"])) & (res["Rank"] <= p["top_n"])]
    adata.uns["tf_regulators"] = res
    adata.uns["tf_regulators_top"] = top.reset_index(drop=True)
    adata.uns["tf_upstream"] = info
    if project is not None:
        from bioflow.figures import save_plot_data
        from bioflow.project import table_path
        res.to_csv(table_path(project, "tf_regulators"), index=False)
        save_plot_data(top, project, "tf_regulators_top")
    return adata
