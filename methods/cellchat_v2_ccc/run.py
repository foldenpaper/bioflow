"""CellChat v2 (Jin, Plikus & Nie, Nat Protoc 2024) through the authors' R package, via official.R.

createCellChat, subsetDB, identifyOverExpressedGenes/Interactions, computeCommunProb, filterCommunication,
computeCommunProbPathway, aggregateNet and netAnalysis_computeCentrality run in CellChat; this file checks the
inputs, picks the organism's database explicitly (never a silent human default), runs one object per split
group (condition) as CellChat's comparison workflow does, and writes the standardized tables. Native CellChat
figures are drawn by CellChat itself when figure_dir is given, with colours from the project's palette_lock.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from bioflow import methods, rcall
from bioflow.project import table_path

DEFAULTS = dict(
    groupby="cell_type",
    organism=None,          # 'human' | 'mouse' (required)
    db_search=None,         # e.g. 'Secreted Signaling'; None = CellChat's default subset (all but Non-protein Signaling)
    split_by=None,          # obs column (condition): one CellChat object per level, then compared
    layer=None,             # log-normalized layer; None = .X
    min_cells=10,
    type="triMean",
    trim=0.1,
    population_size=False,
    nboot=100,
    seed=1,
    save_objects=True,
    figure_dir=None,        # e.g. results/figures/cellchat; None = no native figures
)

_ORGANISM = {"human": "human", "homo sapiens": "human", "mouse": "mouse", "mus musculus": "mouse"}


def _organism(value) -> str:
    if value is None or not str(value).strip():
        raise ValueError("cellchat_v2_ccc needs organism='human' or 'mouse' (CellChatDB.human / CellChatDB.mouse); "
                         "it never assumes human")
    key = str(value).strip().lower().split("(")[0].strip()
    if key not in _ORGANISM:
        raise ValueError(f"CellChatDB has no database for organism {value!r}; use another card or map orthologs")
    return _ORGANISM[key]


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    organism = _organism(p["organism"])  # refuse before touching R
    gkey = p["groupby"]
    if gkey not in adata.obs.columns:
        raise ValueError(f"groupby {gkey!r} not found in adata.obs")
    labels = adata.obs[gkey].astype(str)
    if labels.nunique() < 2:
        raise ValueError("cell-cell communication needs at least 2 cell groups")
    split = None
    if p["split_by"]:
        if p["split_by"] not in adata.obs.columns:
            raise ValueError(f"split_by {p['split_by']!r} not found in adata.obs")
        split = adata.obs[p["split_by"]].astype(str).tolist()
    if p["layer"] is not None and p["layer"] not in adata.layers:
        raise ValueError(f"layer {p['layer']!r} not found")
    X = adata.layers[p["layer"]] if p["layer"] is not None else adata.X
    sample = X[: min(200, adata.n_obs)]
    vals = sample.data if hasattr(sample, "data") else np.asarray(sample).ravel()
    if vals.size and np.allclose(vals, np.round(vals)) and float(np.max(vals)) > 50:
        raise ValueError("CellChat expects log-normalized expression; .X looks like raw counts "
                         "(normalize_total + log1p first, or pass layer=)")

    out_dir = colors = style = None
    if project is not None:
        out_dir = Path(project) / "results" / "cellchat"
        out_dir.mkdir(parents=True, exist_ok=True)
        if p["figure_dir"]:
            from bioflow.figures import LOCK, palette_lock
            colors = palette_lock(project, gkey, sorted(labels.unique()))
            style = str(LOCK)
            Path(project, p["figure_dir"]).mkdir(parents=True, exist_ok=True)

    inputs = {"X": rcall.matrix(X, adata.obs_names.astype(str), adata.var_names.astype(str)),
              "labels": labels.tolist()}
    if split is not None:
        inputs["split"] = split
    r_params = {
        "organism": organism, "db_search": p["db_search"], "min_cells": int(p["min_cells"]),
        "type": str(p["type"]), "trim": float(p["trim"]), "population_size": bool(p["population_size"]),
        "nboot": int(p["nboot"]), "seed": int(p["seed"]),
        "rds_dir": str(out_dir) if (out_dir is not None and p["save_objects"]) else None,
        "figure_dir": str(Path(project, p["figure_dir"])) if (project is not None and p["figure_dir"]) else None,
        "colors": colors, "style_json": style,
    }
    res = rcall.call(methods.get("cellchat_v2_ccc"), inputs, r_params)
    tables = res["tables"]
    adata.uns["cellchat_v2"] = {"values": res.get("values", {}), "versions": res.get("versions", {})}
    for name in ("lr", "pathways", "network", "roles"):
        if name in tables:
            adata.uns["cellchat_v2"][name] = tables[name]
            if project is not None:
                tables[name].to_csv(table_path(project, f"cellchat_{name}"), index=False)
    if project is not None:
        (out_dir / "run.json").write_text(json.dumps({"params": r_params | {"colors": colors},
                                                      "values": res.get("values", {}),
                                                      "versions": res.get("versions", {})},
                                                     indent=2, default=str), encoding="utf-8")
    return adata
