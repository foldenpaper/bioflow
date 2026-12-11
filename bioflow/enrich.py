"""Shared helpers for enrichment cards: gene-set networks, BH, the per-contrast statistic vector."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ORGANISM = {"mus musculus": "mouse", "mouse": "mouse", "homo sapiens": "human", "human": "human",
            "rattus norvegicus": "rat", "rat": "rat"}


def organism_name(org: str | None) -> str:
    if org is None or not str(org).strip():
        return "human"
    s = str(org).strip().lower()
    if s in ORGANISM:
        return ORGANISM[s]
    base = s.split("(")[0].strip()
    if base in ORGANISM:
        return ORGANISM[base]
    raise ValueError(
        f"unsupported organism {org!r} for built-in gene-set resources "
        "(supported: human, mouse, rat; pass explicit dict, library:<id>, or .gmt for other organisms)"
    )


_RESOURCE_LABELS = {
    "hallmark": ("MSigDB Hallmark", "Hallmark gene sets"),
    "go_bp": ("GO Biological Process (MSigDB)", "GO BP gene sets"),
    "go_mf": ("GO Molecular Function (MSigDB)", "GO MF gene sets"),
    "go_cc": ("GO Cellular Component (MSigDB)", "GO CC gene sets"),
    "reactome": ("Reactome (MSigDB)", "Reactome gene sets"),
    "kegg": ("KEGG (MSigDB)", "KEGG gene sets"),
    "wikipathways": ("WikiPathways (MSigDB)", "WikiPathways gene sets"),
}


def genesets_label(gs, *, full: bool = False, base=None, sha: str | None = None) -> str:
    """Human-readable label for plan ``enrichment.gene_sets`` shared across reports and captions."""
    if isinstance(gs, str) and gs in _RESOURCE_LABELS:
        return _RESOURCE_LABELS[gs][0 if full else 1]
    if isinstance(gs, str) and gs.startswith(("library:", "lib:")):
        from . import library, provenance
        try:
            rid, wanted = library._parse_ref(gs)
        except ValueError:
            rid, wanted = gs.split(":", 1)[1].split("/", 1)[0], []
        title = rid
        short_sha = str(sha).strip()[:8] if sha else ""
        try:
            res = library.get_resource(rid, base=base)
            title = res.get("title") or rid
            if not short_sha:
                src_f = None
                rdir = library._safe_resource_dir(base, rid)
                jf = rdir / "genesets.json"
                if jf.is_file() and not jf.is_symlink():
                    src_f = jf
                else:
                    src_f = library.safe_gmt_file(rid, base=base)
                if src_f is not None:
                    short_sha = provenance.sha256(src_f)[:8]
        except Exception:  # noqa: BLE001
            pass
        if full:
            suffix = f" ({short_sha})" if short_sha else ""
            sub = f"/{','.join(wanted)}" if wanted else ""
            return f"library {title}{sub}{suffix}"
        return f"{title} gene sets"
    return "plan gene sets" if full else "gene sets"


def bh(p) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    q = p[ok]
    if not q.size:
        return out
    order = np.argsort(q)
    ranked = q[order] * len(q) / np.arange(1, len(q) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    res = np.empty_like(q)
    res[order] = np.minimum(ranked, 1)
    out[ok] = res
    return out


def to_net(sets, organism: str | None = None, weighted: bool = False, base=None) -> pd.DataFrame:
    """{set: [genes]}, {source: {target: weight}}, library:<id>[/<set>], .gmt path, or decoupler resource -> source/target[/weight]."""
    if isinstance(sets, pd.DataFrame):
        return sets
    if isinstance(sets, Path):
        if not sets.is_file():
            raise FileNotFoundError(f"gene-set file not found: {sets}")
        from . import library, provenance
        provenance.note_input(sets)
        return to_net(library.parse_geneset_file(sets), organism=organism, weighted=weighted, base=base)
    if isinstance(sets, str):
        if sets.startswith(("library:", "lib:")):
            from . import library, provenance
            loaded = library.load_genesets(sets, base=base)
            rid, _ = library._parse_ref(sets)
            src_file = None
            try:
                rdir = library._safe_resource_dir(base, rid)
                jf = rdir / "genesets.json"
                if jf.is_file() and not jf.is_symlink():
                    src_file = jf
            except (FileNotFoundError, ValueError):
                src_file = None
            if src_file is None:
                src_file = library.safe_gmt_file(rid, base=base)
            if src_file is not None:
                provenance.note_input(src_file, url=sets, resource_id=rid)
            return to_net(loaded, organism=organism, weighted=weighted, base=base)
        if sets.lower().endswith(".gmt") and Path(sets).is_file():
            from . import library, provenance
            p = Path(sets)
            provenance.note_input(p)
            return to_net(library.parse_geneset_file(p), organism=organism, weighted=weighted, base=base)
        net = _resource_net(sets, organism_name(organism), base=base)
        return net if weighted or "weight" not in net.columns else net[["source", "target"]]
    rows = []
    for s, genes in sets.items():
        if isinstance(genes, dict):
            rows += [(s, g, float(w)) for g, w in genes.items()]
        else:
            rows += [(s, g, 1.0) for g in genes]
    net = pd.DataFrame(rows, columns=["source", "target", "weight"])
    return net if weighted else net[["source", "target"]]


def _explode_complex_targets(net: pd.DataFrame) -> pd.DataFrame:
    if net.empty or "target" not in net.columns:
        return net
    mask = net["target"].astype(str).str.startswith("COMPLEX:", na=False)
    if not mask.any():
        return net
    out = net.copy()
    out.loc[mask, "target"] = out.loc[mask, "target"].astype(str).str.removeprefix("COMPLEX:").str.split("_")
    out = out.explode("target")
    out["target"] = out["target"].astype(str).str.strip()
    out = out[out["target"] != ""]
    return out.drop_duplicates(["source", "target"]).reset_index(drop=True)


def msigdb_cache_path(organism: str = "human", base=None) -> Path:
    """Return path to the offline MSigDB TSV.GZ table inside ``_library/_msigdb_cache``."""
    from . import library
    org = organism_name(organism)
    return library.library_dir(base) / "_msigdb_cache" / f"msigdb_{org}.tsv.gz"


def load_msigdb(organism: str = "human", *, collection: str | None = None,
                subcollection: str | None = None, base=None) -> pd.DataFrame:
    """Load the cached human or mouse MSigDB gene-set table offline."""
    from . import provenance
    org = organism_name(organism)
    p = msigdb_cache_path(org, base=base)
    if not p.is_file():
        raise FileNotFoundError(
            f"MSigDB cache not found at {p}. Export msigdb_{org}.tsv.gz into _library/_msigdb_cache/ first."
        )
    provenance.note_input(p, resource_id=f"msigdb_cache:{org}")
    df = pd.read_csv(p, sep="\t", keep_default_na=False)
    for col in ("collection", "subcollection", "geneset", "genesymbol"):
        if col not in df.columns:
            raise ValueError(f"MSigDB cache {p} missing required column {col!r}")
    if collection:
        want_c = str(collection).strip().upper()
        df = df[df["collection"].astype(str).str.upper() == want_c]
    if subcollection:
        want_s = str(subcollection).strip().upper()
        df = df[df["subcollection"].astype(str).str.upper() == want_s]
    return df.reset_index(drop=True)


def search_msigdb(pattern: str, organism: str = "human", *, collection: str | None = None,
                  base=None) -> pd.DataFrame:
    """Regex-search MSigDB gene-set names offline and summarize matched sets with gene counts."""
    df = load_msigdb(organism, collection=collection, base=base)
    if not str(pattern or "").strip():
        sub = df
    else:
        mask = df["geneset"].astype(str).str.contains(str(pattern), case=False, regex=True, na=False)
        sub = df.loc[mask]
    if sub.empty:
        return pd.DataFrame(columns=["collection", "subcollection", "geneset", "n_genes"])
    return (
        sub.groupby(["collection", "subcollection", "geneset"], sort=False)["genesymbol"]
        .nunique()
        .reset_index(name="n_genes")
        .sort_values(["collection", "geneset"])
        .reset_index(drop=True)
    )


def _resource_net(name: str, organism: str, base=None) -> pd.DataFrame:
    import contextlib
    import os
    import tempfile
    from . import provenance

    try:
        from filelock import FileLock
    except ModuleNotFoundError:
        FileLock = None

    prefixes = {
        "go_bp": ("GOBP_", "GO_BP_"),
        "go_mf": ("GOMF_", "GO_MF_"),
        "go_cc": ("GOCC_", "GO_CC_"),
        "reactome": ("REACTOME_",),
        "kegg": ("KEGG_",),
        "wikipathways": ("WP_", "WIKIPATHWAYS_"),
    }
    if name not in {"hallmark", "collectri", "progeny", *prefixes}:
        raise ValueError(
            f"unknown gene-set resource {name!r}: hallmark, collectri, progeny, "
            f"{', '.join(prefixes)}, library:<id>, a .gmt path, or a dict"
        )
    cache_root = Path(os.environ.get("BIOFLOW_CACHE") or (Path.home() / ".cache" / "bioflow"))
    folder = cache_root / "genesets"
    folder.mkdir(exist_ok=True, parents=True)
    path = folder / f"{name}_{organism}.tsv"
    lock_ctx = FileLock(str(path) + ".lock") if FileLock is not None else contextlib.nullcontext()
    with lock_ctx:
        if not path.exists():
            net = None
            allow_lib_cache = (base is not None) or bool(os.environ.get("BIOFLOW_LIBRARY")) or (not os.environ.get("BIOFLOW_CACHE"))
            if allow_lib_cache and name in {"hallmark", *prefixes}:
                msig_p = msigdb_cache_path(organism, base=base)
                if msig_p.is_file():
                    raw = load_msigdb(organism, base=base)
                    if name == "hallmark":
                        keep = (
                            raw["collection"].astype(str).str.upper().isin({"H", "MH"})
                            | raw["geneset"].astype(str).str.startswith("HALLMARK_", na=False)
                        )
                    else:
                        keep = raw["geneset"].astype(str).str.startswith(prefixes[name], na=False)
                    net = raw.loc[keep, ["geneset", "genesymbol"]].dropna()
                    net = net[net["genesymbol"].astype(str).str.strip() != ""]
                    net = net.rename(columns={"geneset": "source", "genesymbol": "target"}).drop_duplicates()

            if net is None:
                import decoupler as dc

                try:
                    if name in prefixes:
                        raw = dc.op.resource("MSigDB", organism=organism)
                        keep = raw["geneset"].astype(str).str.startswith(prefixes[name], na=False)
                        net = raw.loc[keep, ["geneset", "genesymbol"]].dropna()
                        net = net.rename(columns={"geneset": "source", "genesymbol": "target"}).drop_duplicates()
                    else:
                        net = getattr(dc.op, name)(organism=organism)
                except Exception as exc:
                    raise RuntimeError(
                        f"Cannot populate {path}. Connect to the resource service or provide a local GMT."
                    ) from exc

            net = _explode_complex_targets(net)
            if net.empty:
                raise RuntimeError(
                    f"Cannot populate {path}. Resource {name!r} returned no gene sets for {organism}."
                )
            with tempfile.NamedTemporaryFile(dir=folder, delete=False) as f:
                temp = Path(f.name)
            try:
                net.to_csv(temp, sep="\t", index=False)
                temp.replace(path)
            finally:
                temp.unlink(missing_ok=True)
    provenance.note_input(path, resource_id=f"{name}:{organism}")
    return _explode_complex_targets(pd.read_csv(path, sep="\t"))


def normalize_metabolite_names(values, mapping=None) -> list[str]:
    import re
    from . import provenance

    def clean(value) -> str:
        text = str(value).strip()
        text = re.sub(r"\s*\[(?:\d*M[^\]]*)\]\d*[+-]?$", "", text, flags=re.I)
        text = re.sub(r"\s+(?:sodium|potassium|lithium|ammonium|hydrochloride)(?:\s+salt)?$", "", text, flags=re.I)
        text = re.sub(r"^(?:dl|[dl]|\([+-]\))[- ]+", "", text, flags=re.I)
        return re.sub(r"[^a-z0-9]+", "", text.casefold())

    synonyms = {
        "lacticacid": "lactate",
        "pyruvicacid": "pyruvate",
        "citricacid": "citrate",
        "succinicacid": "succinate",
        "fumaricacid": "fumarate",
        "malicacid": "malate",
        "glutamicacid": "glutamate",
        "asparticacid": "aspartate",
        "2oxoglutaricacid": "alphaketoglutarate",
        "alphaketoglutaricacid": "alphaketoglutarate",
        "akg": "alphaketoglutarate",
    }
    if mapping is not None:
        if isinstance(mapping, (str, Path)):
            mp = Path(mapping)
            if mp.is_file():
                provenance.note_input(mp)
            table = pd.read_csv(mp)
        else:
            table = mapping
        synonyms.update(
            {clean(a): clean(b) for a, b in table[["alias", "canonical"]].itertuples(index=False, name=None)}
        )
    return [synonyms.get(clean(v), clean(v)) for v in values]


def match_case(net: pd.DataFrame, genes) -> pd.DataFrame:
    """Map net targets onto the data's gene names via HGNC aliases, 1:1 orthologs, and case-insensitive matching."""
    from . import genes as G
    lookup = G.build_data_lookup(genes)
    net = net.copy()
    net["target"] = [G.resolve_symbol(g, lookup) or g for g in net["target"].astype(str)]
    return net.drop_duplicates(["source", "target"])


def deduplicate_sets_jaccard(
    df: pd.DataFrame,
    members_by_set: dict[str, set[str]],
    threshold: float = 0.7,
    *,
    set_col: str = "set",
) -> pd.DataFrame:
    """Collapse redundant pathways (already sorted best-first) whose member Jaccard >= threshold."""
    if df.empty or threshold is None:
        return df
    thr = float(threshold)
    if not (0.0 < thr <= 1.0):
        raise ValueError("deduplicate_jaccard must be in (0, 1]")
    kept_idx: list[int] = []
    kept_sets: list[tuple[str, set[str], list[str]]] = []
    has_dir = "direction" in df.columns
    for idx, row in df.iterrows():
        sname = str(row[set_col])
        sdir = str(row["direction"]) if has_dir else ""
        mem = members_by_set.get(sname) or set()
        merged_into = None
        if mem:
            for k_i, (k_dir, k_mem, k_subs) in enumerate(kept_sets):
                if has_dir and k_dir != sdir:
                    continue
                union = len(mem | k_mem)
                if union > 0 and (len(mem & k_mem) / union) >= thr:
                    k_subs.append(sname)
                    merged_into = k_i
                    break
        if merged_into is None:
            kept_idx.append(idx)
            kept_sets.append((sdir, mem, []))
    out = df.loc[kept_idx].copy().reset_index(drop=True)
    out["collapsed_sets"] = [";".join(subs) for _, _, subs in kept_sets]
    return out


def stat_frame(de: pd.DataFrame, stat: str = "stat", name: str = "contrast") -> pd.DataFrame:
    d = de.dropna(subset=[stat]).drop_duplicates("gene")
    return pd.DataFrame([d[stat].values], index=[name], columns=d["gene"].astype(str).values)


def de_tables(adata, de_key: str) -> dict:
    """{group: DE table}; a single table becomes {'': table}."""
    de = adata.uns.get(de_key)
    if de is None:
        raise ValueError(f"uns['{de_key}'] has no DE result; run a DE card first")
    return dict(de) if isinstance(de, dict) else {"": de}


def _sorted_stats(stats: pd.Series) -> pd.Series:
    s = pd.to_numeric(pd.Series(stats), errors="coerce").dropna()
    s.index = s.index.astype(str)
    s = s[~s.index.duplicated(keep="first")]
    order = np.argsort(-s.to_numpy(dtype=float), kind="mergesort")
    return s.iloc[order]


def running_enrichment(stats: pd.Series, genes, weight: float = 1.0) -> dict:
    """Exact Subramanian weighted KS running enrichment score, curve vertices, hit ticks, and leading edge."""
    s = _sorted_stats(stats)
    n = len(s)
    in_set = {str(g) for g in genes}
    hits = np.flatnonzero(s.index.isin(in_set))
    if n == 0 or len(hits) == 0 or len(hits) == n:
        ranks = [0, n] if n > 0 else [0]
        es_vals = [0.0] * len(ranks)
        return {
            "es": 0.0,
            "n_genes": int(len(hits)),
            "n_total": int(n),
            "leading_edge": [],
            "curve": pd.DataFrame({"rank": ranks, "es": es_vals}),
            "ticks": (hits + 1).astype(int),
        }
    vals_arr = np.abs(s.to_numpy(dtype=float)[hits]) ** float(weight)
    nr = float(vals_arr.sum())
    p_hit = vals_arr / nr if nr > 0 else np.full(len(hits), 1.0 / len(hits), dtype=float)
    miss_step = 1.0 / (n - len(hits))
    cum_hit = np.cumsum(p_hit)
    cum_hit_before = np.concatenate(([0.0], cum_hit[:-1]))
    misses_before = hits - np.arange(len(hits))
    es_before = cum_hit_before - misses_before * miss_step
    es_after = cum_hit - misses_before * miss_step

    i_pos = int(np.argmax(es_after))
    max_pos = float(es_after[i_pos])
    i_neg = int(np.argmin(es_before))
    min_neg = float(es_before[i_neg])
    if max_pos >= abs(min_neg):
        es = max_pos
        leading_edge = s.index[hits[: i_pos + 1]].tolist()
    else:
        es = min_neg
        leading_edge = s.index[hits[i_neg:]][::-1].tolist()

    ranks, curve_es, last = [0], [0.0], 0
    for i, h in enumerate(hits):
        r_prev, r_cur = int(h), int(h) + 1
        if r_prev > last:
            ranks.append(r_prev)
            curve_es.append(float(es_before[i]))
        ranks.append(r_cur)
        curve_es.append(float(es_after[i]))
        last = r_cur
    if last < n:
        ranks.append(n)
        curve_es.append(0.0)
    return {
        "es": float(es),
        "n_genes": int(len(hits)),
        "n_total": int(n),
        "leading_edge": leading_edge,
        "curve": pd.DataFrame({"rank": ranks, "es": curve_es}),
        "ticks": (hits + 1).astype(int),
    }


def rank_profile(stats: pd.Series, n_bins: int = 200) -> pd.DataFrame:
    """Binned descending gene-ranking statistics for GSEA rank gradient bars."""
    s = _sorted_stats(stats)
    n = len(s)
    if n == 0:
        return pd.DataFrame(columns=["rank", "stat", "n_genes"])
    k = min(max(int(n_bins), 2), n)
    vals = s.to_numpy(dtype=float)
    rows = [(float(idx.mean() + 1.0), float(vals[idx].mean()), int(n)) for idx in np.array_split(np.arange(n), k)]
    return pd.DataFrame(rows, columns=["rank", "stat", "n_genes"])


# Charoentong et al. 2017 Cell Rep 18:248, Table S6 "List of Pancancer immune metagenes" (28 cell types, 782 genes),
# the journal's own supplementary file, pinned by SHA-256 and cached (never stored in this repository)
CHAROENTONG_URL = "https://ars.els-cdn.com/content/image/1-s2.0-S2211124716317090-mmc3.xlsx"
CHAROENTONG_SHA = "c4668ba0eafdbc88853e2f486a5278330cb3175ce4d44753f331a01b744db0c7"


def charoentong_immune_sets():
    """The 28 immune cell metagene sets of Charoentong et al. 2017 as published (columns set, gene, immunity);
    only runs of blank space in the cell-type names are collapsed."""
    import pandas as pd

    from .bench_cases import _fetch_public_bench
    f = _fetch_public_bench("charoentong2017_tableS6.xlsx", CHAROENTONG_URL, CHAROENTONG_SHA)
    t = pd.read_excel(f, sheet_name=0, header=2).dropna(subset=["Metagene", "Cell type"])
    return pd.DataFrame({"set": t["Cell type"].astype(str).str.split().str.join(" "),
                         "gene": t["Metagene"].astype(str).str.strip(), "immunity": t["Immunity"].astype(str)})
