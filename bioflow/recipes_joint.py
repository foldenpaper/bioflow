"""Steps across datasets (plan.yaml `joint`): run after every dataset block of `bioflow run`.

concordance (multiomics_concordance) per pair of layers -> joint_pca (multiomics_joint_pca) on layers
that share samples -> targets (target_prioritization: DE of the primary layer plus agreement in the
others) -> docking (vina_structure_docking, only with prepared structures in joint.params.docking).
Outputs go to results/tables/joint/ and results/figures/plot_data/joint/; progress.md gets a `joint` row.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import methods, notebook as nb, rules
from .execution import JOINT_CARDS
from .provenance import RuntimeValue, note_skip

JOINT = "joint"


def _de_of(ctx, ds):
    de = (ctx.get("de", {}).get(ds) or {}).get("all")
    return de if isinstance(de, pd.DataFrame) and len(de) else None


def _same_contrast(ctx, a, b) -> bool:
    ca, cb = ctx.get("contrast", {}).get(a) or {}, ctx.get("contrast", {}).get(b) or {}
    key = lambda c: (str(c.get("treated", "")).lower(), str(c.get("reference", "")).lower())  # noqa: E731
    return bool(ca) and key(ca) == key(cb)


def _pairs(plan, ctx):
    layers = [d for d in plan.get("datasets") or [] if d.get("recipe") in rules.LAYER_RECIPES]
    return [(a["id"], b["id"]) for i, a in enumerate(layers) for b in layers[i + 1:]
            if a["modality"] != b["modality"] and _de_of(ctx, a["id"]) is not None
            and _de_of(ctx, b["id"]) is not None]


def _with_de(ctx, ds):
    a = ctx["adata"][ds].copy()
    a.uns["de"] = _de_of(ctx, ds)
    c = ctx["contrast"][ds]
    a.uns["contrast"] = {"treated": str(c["treated"]), "reference": str(c["reference"])}
    return a


def _by_sample(a, mapping: dict | None):
    a = a.copy()
    names = a.obs["sample"].astype(str) if "sample" in a.obs else pd.Series(a.obs_names, index=a.obs_names)
    a.obs_names = [str((mapping or {}).get(x, x)) for x in names]
    return a


def evidence_from_layers(primary: pd.DataFrame, others: dict[str, pd.DataFrame]) -> dict[str, dict]:
    """Per other layer: log2FC in the direction of the primary layer's change (agreement > 0, conflict < 0).
    Genes are matched case-insensitively (RNA symbols vs protein gene names)."""
    sign = np.sign(primary.set_index(primary["gene"].astype(str).str.upper())["log2FoldChange"])
    sign = sign[~sign.index.duplicated()]
    out = {}
    for name, de in others.items():
        t = de.dropna(subset=["log2FoldChange"]).copy()
        t["key"] = t["gene"].astype(str).str.upper()
        t = t.drop_duplicates("key").set_index("key")
        shared = t.index.intersection(sign.index)
        up = primary.assign(key=primary["gene"].astype(str).str.upper()).drop_duplicates("key")
        gene_of = dict(zip(up["key"], up["gene"].astype(str)))
        out[f"agree_{name}"] = {gene_of[k]: float(t.at[k, "log2FoldChange"] * sign[k]) for k in shared}
    return {k: v for k, v in out.items() if v}


def run_joint(project, plan: dict, ctx: dict) -> dict:
    steps = (plan.get("joint") or {}).get("steps") or []
    params = (plan.get("joint") or {}).get("params") or {}
    if not steps:
        return {}
    summary: dict = {}
    pairs = [(a, b) for a, b in _pairs(plan, ctx) if _same_contrast(ctx, a, b)]
    if not pairs:
        for name in ("concordance", "joint_pca", "targets"):
            if rules.card_for(steps, name):
                note_skip(project, JOINT, name, "no eligible dataset pairs")
    skipped = [(a, b) for a, b in _pairs(plan, ctx) if (a, b) not in pairs]
    for a, b in skipped:
        nb.log(project, f"joint: {a} vs {b} skipped, contrast levels differ "
                        f"({ctx['contrast'][a]} vs {ctx['contrast'][b]})")
    if rules.card_for(steps, "concordance") and pairs:
        summary["concordance"] = {}
        ckw = {k: v for k, v in (params.get("concordance") or {}).items() if k != "other"}
        for a, b in pairs:
            ds = JOINT if len(pairs) == 1 else f"{JOINT}__{a}__{b}"
            out = methods.run(JOINT_CARDS["concordance"], _with_de(ctx, a), project, dataset=ds,
                              other=RuntimeValue(_with_de(ctx, b), f"upstream_dataset:{b}"), **ckw)
            summary["concordance"][f"{a} vs {b}"] = out.uns["multiomics_statistics"]
    if rules.card_for(steps, "joint_pca") and pairs:
        smap = (params.get("joint_pca") or {}).get("sample_map") or {}
        jkw = {"seed": plan.get("seed", 0), **{k: v for k, v in (params.get("joint_pca") or {}).items() if k not in ("sample_map", "blocks")}}
        layers = {ds: _by_sample(ctx["adata"][ds], smap.get(ds)) for ds in dict.fromkeys(x for p in pairs for x in p)}
        first, *rest = layers
        if len(set(layers[first].obs_names).intersection(*[set(layers[r].obs_names) for r in rest])) >= 3:
            out = methods.run(JOINT_CARDS["joint_pca"], layers[first], project, dataset=JOINT,
                              blocks=RuntimeValue({r: layers[r] for r in rest}, "upstream_layers:" + ",".join(rest)),
                              **jkw)
            summary["joint_pca"] = {"samples": int(out.uns["joint_pca"].shape[0]),
                                    "rv": out.uns["joint_rv"].to_dict("records")}
        else:
            note_skip(project, JOINT, "joint_pca", "fewer than 3 shared samples")
            nb.log(project, "joint: joint PCA skipped, fewer than 3 shared samples (add joint.params.joint_pca.sample_map)")
    if rules.card_for(steps, "targets") and pairs:
        modality = {d["id"]: str(d.get("modality", "")) for d in plan.get("datasets") or []}
        rna = [ds for p in pairs for ds in p if "RNA" in modality.get(ds, "")]
        order = list(dict.fromkeys([*rna, *(x for p in pairs for x in p)]))
        primary, others = order[0], order[1:]
        kw = dict(params.get("targets") or {})
        ev = {**evidence_from_layers(_de_of(ctx, primary), {o: _de_of(ctx, o) for o in others}),
              **(kw.pop("evidence", None) or {})}
        out = methods.run(JOINT_CARDS["targets"], _with_de(ctx, primary), project, dataset=JOINT,
                          evidence=RuntimeValue(ev, "upstream_de_layers:" + ",".join([primary, *others])), **kw)
        summary["targets"] = {"primary": primary, "evidence": list(ev),
                              "top": out.uns["target_scores"]["gene"].head(10).tolist()}
    dock = params.get("docking") or {}
    if rules.card_for(steps, "docking") == JOINT_CARDS["docking"]:
        if all(dock.get(k) for k in ("receptor", "ligand", "center", "box")):
            first = next(iter(ctx.get("adata") or {}), None)
            out = methods.run(JOINT_CARDS["docking"], ctx["adata"][first], project, dataset=JOINT, **dock)
            summary["docking"] = out.uns["docking_poses"].head(3).to_dict("records")
        else:
            note_skip(project, JOINT, "docking", "incomplete parameters")
            nb.log(project, "joint: docking chosen but joint.params.docking lacks receptor, ligand, center or box")
    return summary
