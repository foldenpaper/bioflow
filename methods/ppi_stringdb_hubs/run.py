"""PPI network of DE genes from STRING and hub genes from igraph centralities, via official.R.

Gene choice (from uns['bulk_de'] or an explicit list) and the hub ranking order are bookkeeping here; mapping and
interactions come from STRINGdb, centralities from igraph. The STRING files are cached under
~/.cache/bioflow/stringdb (about 100 MB per species; the first run downloads them).
"""
from __future__ import annotations

import os
from pathlib import Path

import pandas as pd

from bioflow import methods, rcall
from bioflow.species import TAXON, guess_species

DEFAULTS = dict(
    genes=None,              # explicit gene list; None: DE genes from uns[de_key]
    de_key="bulk_de",
    alpha=0.05,
    lfc_cut=1.0,
    rank_by="padj",          # padj | pvalue: which column orders the DE genes before max_genes
    max_genes=300,
    species="auto",          # auto | human | mouse | rat | NCBI taxon id
    score_threshold=400,     # STRING combined score (400 = medium confidence, STRING's default)
    network_type="full",     # full | physical
    string_version="12.0",
    hub_by="degree",         # degree | betweenness | closeness | eigen_centrality
    n_hubs=10,
    cache_dir=None,
)


def _pick_genes(adata, p) -> list[str]:
    if p["genes"] is not None:
        return [str(g) for g in p["genes"]]
    de = adata.uns.get(p["de_key"])
    if de is None:
        raise ValueError(f"ppi_stringdb_hubs needs genes=[...] or a DE table in uns['{p['de_key']}']")
    de = de.dropna(subset=[p["rank_by"]])
    lfc = "log2FoldChange" if "log2FoldChange" in de else "logFC"
    keep = de[(de[p["rank_by"]] < p["alpha"]) & (de[lfc].abs() >= p["lfc_cut"])]
    return keep.sort_values(p["rank_by"])["gene"].astype(str).head(int(p["max_genes"])).tolist()


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    genes = _pick_genes(adata, p)
    if len(genes) < 5:
        raise ValueError(f"ppi_stringdb_hubs: only {len(genes)} genes pass the selection; a network needs more")
    sp = guess_species(genes) if p["species"] == "auto" else p["species"]
    taxon = int(TAXON.get(str(sp), sp))
    cache = Path(p["cache_dir"] or os.environ.get("BIOFLOW_STRINGDB_CACHE")
                 or Path.home() / ".cache" / "bioflow" / "stringdb")
    cache.mkdir(parents=True, exist_ok=True)
    res = rcall.call(methods.get("ppi_stringdb_hubs"), {"genes": pd.DataFrame({"gene": genes})}, {
        "taxon": taxon, "score_threshold": int(p["score_threshold"]), "network_type": p["network_type"],
        "string_version": str(p["string_version"]), "cache_dir": str(cache)})
    nodes = res["tables"]["nodes"].rename_axis("gene").reset_index()
    nodes["gene"] = nodes["gene"].astype(str)
    if p["hub_by"] not in nodes:
        raise ValueError("hub_by must be one of degree, betweenness, closeness, eigen_centrality")
    nodes = nodes.sort_values([p["hub_by"], "degree"], ascending=False).reset_index(drop=True)
    nodes["hub_rank"] = range(1, len(nodes) + 1)
    nodes["is_hub"] = (nodes["hub_rank"] <= int(p["n_hubs"])) & (nodes["degree"] > 0)
    de = adata.uns.get(p["de_key"])
    if de is not None and p["genes"] is None:
        lfc = "log2FoldChange" if "log2FoldChange" in de else "logFC"
        nodes["log2FoldChange"] = nodes["gene"].map(de.drop_duplicates("gene").set_index("gene")[lfc])
    edges = res["tables"]["edges"].reset_index(drop=True)
    info = {"taxon": taxon, "species": sp, "string_version": p["string_version"],
            "score_threshold": int(p["score_threshold"]), "network_type": p["network_type"],
            "hub_by": p["hub_by"], "input_genes": genes, "hubs": nodes.loc[nodes["is_hub"], "gene"].tolist(),
            "versions": res["versions"], **res["values"],
            "note": "cytoHubba MCC is not computed: it has no R or Python package (Cytoscape plug-in only)"}
    adata.uns["ppi_nodes"] = nodes
    adata.uns["ppi_edges"] = edges
    adata.uns["ppi"] = info
    if project is not None:
        from bioflow.figures import save_plot_data
        from bioflow.project import table_path
        nodes.to_csv(table_path(project, "ppi_nodes"), index=False)
        edges.to_csv(table_path(project, "ppi_edges"), index=False)
        save_plot_data(edges, project, "ppi_edges")
        save_plot_data(nodes, project, "ppi_nodes")
    return adata
