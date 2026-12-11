"""Over-representation of significant features in sets with clusterProfiler::enricher (via official.R).

backend="auto" uses clusterProfiler when it is installed, else `_enricher_scipy`, the same test with enricher's
conventions (tests/test_bulk_official.py checks both agree where clusterProfiler exists); uns["ora_backend"] says which.

Hits are split by direction (up, down); the background passed as `universe` is every tested feature.
clusterProfiler keeps only universe features that belong to at least one set (its documented behaviour),
so n_background is that annotated universe; padj is enricher's BH within each direction."""
from __future__ import annotations

import pandas as pd
from scipy.stats import hypergeom

from bioflow import enrich, methods, rcall
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(de_key="de", sets=None, organism="human", padj=0.05, lfc=0.0, min_size=3, top=10,
                id_col="gene", deduplicate_jaccard=None, backend="auto", parts=None, directions="split",
                go_ont="BP", go_simplify=0.7, go_cutoff=0.05, max_size=500)


def _enricher_scipy(net_u: pd.DataFrame, universe: list[str], hits: dict[str, list[str]], min_size: int) -> pd.DataFrame:
    """Fallback when clusterProfiler is not installed: the same hypergeometric test with enricher's conventions
    (DOSE enricher_internal), so both backends give one definition. Background N = universe features in at least
    one set; n = hits in that background; sets with min_size <= M; only sets with a hit; BH within direction."""
    ext = set(net_u["target"])
    sets = {str(k): set(v) for k, v in net_u.groupby("source")["target"]}
    rows = []
    for direction, h in hits.items():
        q = [g for g in h if g in ext]
        if not q:
            continue
        qs = set(q)
        N, n = len(ext), len(q)
        part = []
        for term, members in sets.items():
            M, k = len(members), len(members & qs)
            if k == 0 or M < min_size:
                continue
            part.append({"ID": term, "Count": k, "GeneRatio": f"{k}/{n}", "BgRatio": f"{M}/{N}",
                         "pvalue": float(hypergeom.sf(k - 1, N, M, n)),
                         "geneID": "/".join(g for g in q if g in members), "direction": direction})
        if part:
            t = pd.DataFrame(part)
            t["p.adjust"] = enrich.bh(t["pvalue"])
            rows.append(t.sort_values("pvalue", kind="mergesort"))
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def _enricher(net_u, universe, hits, min_size, backend):
    if backend not in ("auto", "clusterProfiler", "scipy"):
        raise ValueError("backend must be auto, clusterProfiler or scipy")
    use_r = backend == "clusterProfiler" or (backend == "auto" and not rcall.missing(["clusterProfiler"]))
    if use_r:
        r = rcall.call(methods.get("ora_hypergeom"), {"net": net_u.reset_index(drop=True), "universe": universe,
                                                      "hits": hits}, {"min_size": int(min_size), "part": "sets"})["tables"]["ora"]
        return r, "clusterProfiler"
    return _enricher_scipy(net_u, universe, hits, int(min_size)), "scipy"


ORGDB = {"human": ("org.Hs.eg.db", "human"), "mouse": ("org.Mm.eg.db", "mouse"), "rat": ("org.Rn.eg.db", "rat")}


def _annotation_ora(part, universe, hits, p):
    """GO (enrichGO + simplify) or Reactome (ReactomePA enrichPathway) on the organism's OrgDb, in R."""
    org = enrich.organism_name(p["organism"])
    if org not in ORGDB:
        raise ValueError(f"ora_hypergeom part {part}: organism {p['organism']!r} has no OrgDb mapping "
                         f"({', '.join(ORGDB)})")
    orgdb, react = ORGDB[org]
    need = ["clusterProfiler", orgdb] + (["ReactomePA"] if part == "reactome" else [])
    miss = rcall.missing(need)
    if miss:
        raise RuntimeError(f"ora_hypergeom part {part} needs R packages: {', '.join(miss)} "
                           f"(BiocManager::install(c({', '.join(repr(m) for m in miss)})))")
    simp = p["go_simplify"]
    r = rcall.call(methods.get("ora_hypergeom"), {"universe": universe, "hits": hits},
                   {"min_size": int(p["min_size"]), "part": part, "orgdb": orgdb, "go_ont": p["go_ont"], "go_cutoff": float(p["go_cutoff"]),
                    "simplify_cutoff": None if simp in (None, False) else float(simp),
                    "reactome_organism": react, "max_size": int(p["max_size"])})["tables"]["ora"]
    return r


def _odds_ratio(k: int, n_hits: int, set_size: int, n_bg: int) -> float:
    if k == 0 or n_hits == 0 or set_size == 0 or n_bg <= 0:
        return 0.0
    a = float(k)
    b = float(max(n_hits - k, 0))
    c = float(max(set_size - k, 0))
    d = float(max(n_bg - n_hits - set_size + k, 0))
    if b == 0.0 or c == 0.0 or d == 0.0:
        a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    return (a * d) / (b * c)


def _standard_table(r: pd.DataFrame) -> pd.DataFrame:
    """clusterProfiler result (enricher / enrichGO / enrichPathway) -> the card's table."""
    k = r["Count"].astype(int)
    n_hits = r["GeneRatio"].astype(str).str.split("/").str[1].astype(int)
    set_size = r["BgRatio"].astype(str).str.split("/").str[0].astype(int)
    n_bg = r["BgRatio"].astype(str).str.split("/").str[1].astype(int)
    t = pd.DataFrame({
        "set": r["ID"].astype(str), "description": r["Description"].astype(str) if "Description" in r else r["ID"].astype(str),
        "direction": r["direction"].astype(str), "overlap": k,
        "set_size": set_size, "n_hits": n_hits, "n_background": n_bg,
        "fold_enrichment": ((k / n_hits) / (set_size / n_bg)).round(6),
        "odds_ratio": [round(float(_odds_ratio(int(a), int(b), int(c), int(e))), 6)
                       for a, b, c, e in zip(k, n_hits, set_size, n_bg)],
        "pvalue": r["pvalue"].astype(float), "padj": r["p.adjust"].astype(float),
        "features": r["geneID"].astype(str).str.replace("/", ";", regex=False),
    })
    t["score"] = t["overlap"] / t["set_size"] * t["direction"].map({"up": 1, "down": -1, "all": 1})
    return t.sort_values(["padj", "pvalue", "fold_enrichment"], ascending=[True, True, False]).reset_index(drop=True)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    parts0 = methods.parts_enabled(methods.get("ora_hypergeom"), p.get("parts"))
    if "sets" in parts0 and p["sets"] is None:
        raise ValueError("sets are required: {set name: [feature ids]} or a resource name "
                         "(or switch the part off: parts: {sets: false, go: true})")
    net = enrich.to_net(p["sets"], p["organism"]) if "sets" in parts0 else None
    metabolite = p.get("modality", adata.uns.get("modality")) == "metabolomics"
    if metabolite and net is not None:
        net = net.copy()
        net["target"] = enrich.normalize_metabolite_names(net["target"], p.get("mapping"))
        net = net[net["target"] != ""].drop_duplicates(["source", "target"])
    parts = parts0
    if p["directions"] not in ("split", "combined"):
        raise ValueError("directions must be 'split' (up and down tested apart) or 'combined'")
    outs = {part: {} for part in parts}
    backends: set[str] = set()
    for group, de in enrich.de_tables(adata, p["de_key"]).items():
        d = de.dropna(subset=["padj"]).copy()
        if metabolite:
            d[p["id_col"]] = enrich.normalize_metabolite_names(d[p["id_col"]], p.get("mapping"))
            d = d[d[p["id_col"]] != ""]
            sort_cols = [c for c in ("padj", "pvalue") if c in d.columns]
            if sort_cols:
                d = d.sort_values(sort_cols, kind="mergesort")
            d = d.drop_duplicates(p["id_col"], keep="first")
            net_use = net
        elif net is not None:
            net_use = enrich.match_case(net, d[p["id_col"]].astype(str))
        universe = sorted(set(d[p["id_col"]].astype(str)))
        sig = d.padj < p["padj"]
        if p["directions"] == "combined":
            masks = (("all", d.log2FoldChange.abs() > p["lfc"]),)
        else:
            masks = (("up", d.log2FoldChange > p["lfc"]), ("down", d.log2FoldChange < -p["lfc"]))
        hits = {direction: sorted(set(d.loc[sig & mask, p["id_col"]].astype(str))) for direction, mask in masks}
        if not any(hits.values()):
            continue
        for part in parts:
            members_map: dict[str, set[str]] = {}
            if part == "sets":
                net_u = net_use[net_use["target"].astype(str).isin(universe)][["source", "target"]].astype(str)
                members_map = {str(k): set(v) for k, v in net_u.groupby("source")["target"]}
                if net_u.empty:
                    continue
                r, used = _enricher(net_u, universe, hits, p["min_size"], p["backend"])
                backends.add(used)
            else:
                r = _annotation_ora(part, universe, hits, p)
                backends.add(f"{part}:clusterProfiler" + ("+ReactomePA" if part == "reactome" else ""))
            if r.empty:
                continue
            t = _standard_table(r)
            if part == "sets" and p.get("deduplicate_jaccard") is not None:
                t = enrich.deduplicate_sets_jaccard(t, members_map, float(p["deduplicate_jaccard"]), set_col="set")
            outs[part][group] = t
            if project is not None:
                stem = "ora" if part == "sets" else f"ora_{part}"
                suffix = f"_{group}" if group else ""
                t.to_csv(table_path(project, f"{stem}{suffix}"), index=False)
                top = (t.groupby("direction", sort=False).head(p["top"])
                       if part != "sets" and p["directions"] == "split" else t.head(p["top"]))
                lab = top["set"] if part == "sets" else top["description"]
                top = top.assign(term=lab + (" (" + top["direction"] + ")" if p["directions"] == "split" else ""),
                                 gene_ratio=top["overlap"] / top["n_hits"])
                save_plot_data(top[["term", "score", "padj", "set", "description", "direction", "overlap",
                                    "n_hits", "gene_ratio", "fold_enrichment"]].reset_index(drop=True), project,
                               f"{stem}{suffix}")
    for part, out in outs.items():
        adata.uns["ora" if part == "sets" else f"ora_{part}"] = out.get("", out)
    adata.uns["ora_parts"] = {"parts": parts, "directions": p["directions"],
                              "sets_backend": sorted(b for b in backends if b in ("clusterProfiler", "scipy"))}
    adata.uns["ora_backend"] = ",".join(sorted(backends))
    return adata
