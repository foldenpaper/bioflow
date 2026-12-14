"""Generic analysis recipes that `bioflow run` executes from plan.yaml.

Generalized from docs/examples/02_ir_liver_gse315482.py (the worked real-data example).

- sc_condition: download -> QC (MAD) -> doublets -> normalize/HVG/PCA -> [Harmony] ->
  Leiden + marker annotation -> composition -> pseudobulk DESeq2 per cell type -> figure.
- spatial_condition: download -> QC -> normalize -> marker-named expression clusters ->
  squidpy statistics per section -> [gradient tertiles, e.g. liver zonation] ->
  pseudobulk DESeq2 per cluster or tertile -> [signature from an sc dataset] -> figure.

Each recipe returns a summary dict (also written to results/summary/<id>.json), which the
report draft reads, so numbers in the report always come from the run.
"""
from __future__ import annotations

import json
import re
import shutil
import time
from pathlib import Path

import numpy as np
import pandas as pd

from . import decisions, execution, gate, io, methods, notebook as nb, shared
from .execution import card_for as _card, design_choice as _design_choice
from .decisions import DecisionPending
from .figures import layout, save_figure, save_plot_data
from .project import output_group


def _safe(name: str) -> str:
    return str(name).replace(" ", "_").replace("/", "_")


def _step(project, ds, num, status, method="", note=""):
    nb.set_step(project, ds, num, status, method=method, note=note)


def _tables(project, ds) -> Path:
    t = Path(project) / "results" / "tables" / ds
    t.mkdir(parents=True, exist_ok=True)
    return t


def load_dataset(project, d: dict, data_dir: Path, quick: bool = False, seed: int = 0):
    """Download each sample's files and read them into one AnnData."""
    import scanpy as sc

    ds = d["id"]
    _step(project, ds, "00", "running", "bioflow.io")
    parts = []
    for s in d["samples"]:
        if s.get("excluded") or s["sample"] in user_excluded(project, ds, d.get("source_dataset")):
            continue
        obs = {**(s.get("covariates") or {}), "gsm": s["gsm"]}
        if s.get("batch"):
            obs["batch"] = s["batch"]
        try:
            files = [io.download(u, data_dir / d["gse"]) for u in s["files"]]
            parts.append(io.read_sample(s["reader"], files, s["sample"], s["condition"], obs))
        except Exception as e:  # noqa: BLE001  files missing or not matching the sample sheet
            from . import provenance

            choice = decisions.ask(
                project, f"{ds}:sample:{s['sample']}", f"Sample {s['sample']} cannot be read",
                options=[{"id": "exclude", "label": "Leave this sample out",
                          "consequence": "Its group has one replicate fewer."},
                         {"id": "stop", "label": "Stop this dataset",
                          "consequence": "Nothing else runs for it until the files are fixed."}],
                recommended="exclude", detail=provenance.safe_text(f"{type(e).__name__}: {e}", 200), dataset=ds, step="00")
            if choice == "stop":
                raise DecisionPending(decisions.find(project, f"{ds}:sample:{s['sample']}")) from e
    adata = io.concat(parts, project=project, dataset=ds)
    if quick:
        sc.pp.subsample(adata, n_obs=min(6000, adata.n_obs), random_state=seed)
    adata.uns["dataset"] = ds
    counts = adata.obs["sample"].value_counts().reindex([s["sample"] for s in d["samples"]])
    unit = "spots" if d["modality"] == "spatial" else "cells"
    _step(project, ds, "00", "done", "bioflow.io", f"{adata.n_obs:,} {unit} × {adata.n_vars:,} genes; "
          + ", ".join(f"{k} {v:,}" for k, v in counts.items()))
    nb.upsert_dataset(project, ds, status="downloaded")
    return adata


def user_excluded(project, ds: str, parent: str | None = None) -> set:
    """Samples the user chose to leave out (sample or QC decisions answered 'exclude')."""
    prefixes = {f"{ds}:"} | ({f"{parent}:"} if parent else set())
    return {
        dec["key"].split(":")[2]
        for dec in decisions.load(project)
        if any(dec["key"].startswith(px) for px in prefixes)
        and dec["key"].split(":")[1] in ("sample", "qc")
        and dec.get("chosen") == "exclude"
    }


def qc_decisions(project, ds: str, max_loss: float = 0.3) -> None:
    """notify: a sample lost > 30 % of cells, or the auto mt cap reached its ceiling."""
    f = _tables(project, ds) / "qc_summary.csv"
    if not f.exists():
        return
    q = pd.read_csv(f)
    if "max_pct_mt_used" in q:
        decisions.auto(project, f"{ds}:qc:mt_cap", f"mt cap {q['max_pct_mt_used'].iloc[0]}%",
                       "computed from the data (median + 3 MAD, clipped to 10–50 %)", dataset=ds, step="01")
    for r in q.itertuples():
        loss = r.n_removed / max(r.n_cells_before, 1)
        flag = str(getattr(r, "flag", "") or "")
        if loss <= max_loss and "high mt" not in flag:
            continue
        why = []
        if loss > max_loss:
            why.append(f"QC removed {loss:.0%} of its cells ({r.n_cells_before} → {r.n_cells_after})")
        if "high mt" in flag:
            why.append(f"median mt {r.median_pct_mt}% close to the cap {r.max_pct_mt_used}%")
        decisions.notify(project, f"{ds}:qc:{r.sample}", f"Sample {r.sample}: " + "; ".join(why),
                         "Kept with the computed thresholds. Leave it out if you think the sample is damaged.",
                         dataset=ds, step="01",
                         options=[{"id": "keep", "label": "Keep the sample", "consequence": "No change."},
                                  {"id": "exclude", "label": "Leave the sample out",
                                   "consequence": "It is dropped on the next run."}],
                         recommended="keep")


def prefix_settings(project, d: dict, ctx: dict, design=None) -> dict:
    """Everything the shared first steps (download to annotation) depend on; its hash names the
    program's shared processed object (bioflow.shared). Changing any of it gives a new object."""
    from . import adhoc

    p = d.get("params", {})
    keys = ("qc", "doublets", "normalize", "integrate", "annotation", "domains")
    p_steps = {}
    adhoc_hashes = {}
    for st in d.get("steps", []):
        sn = st.get("step")
        if sn in ("doublets", "integration", "annotation", "domains", "qc", "normalize"):
            p_steps[sn] = st.get("card")
            if st.get("card") == "adhoc":
                rf = adhoc.step_dir(project, sn) / "run.py"
                if rf.exists():
                    adhoc_hashes[sn] = adhoc.code_sha256(rf)
    out = {"recipe": d.get("recipe"), "gse": d.get("gse"),
           "samples": [{k: s.get(k) for k in ("gsm", "sample", "condition", "batch", "covariates", "reader", "files", "excluded")}
                       for s in d.get("samples", [])],
           "excluded_by_user": sorted(user_excluded(project, d["id"], d.get("source_dataset"))),
           "steps": p_steps,
           "params": {k: p.get(k) for k in keys if k in p},
           "design": design, "seed": ctx.get("seed", 0),
           "quick": bool(ctx.get("quick")) and d.get("recipe") == "sc_condition"}  # spatial never subsamples
    if adhoc_hashes:
        out["adhoc_sha"] = adhoc_hashes
    return out


def _marker_fingerprint(markers):
    """Capture external marker file/library content so updates invalidate `annotated` checkpoints."""
    from . import provenance
    if not isinstance(markers, (str, Path)):
        return None
    s = str(markers).strip()
    if not s:
        return None
    if s.startswith(("library:", "lib:")):
        from . import library
        try:
            rid, _ = library._parse_ref(s)
            rdir = library._safe_resource_dir(None, rid)
            jf = rdir / "genesets.json"
            if jf.is_file() and not jf.is_symlink():
                return provenance.sha256(jf)
            gf = library.safe_gmt_file(rid)
            if gf is not None and gf.is_file():
                return provenance.sha256(gf)
        except Exception:  # noqa: BLE001
            return s
        return s
    p = Path(s)
    return provenance.sha256(p) if p.is_file() else s


def _input_hashes(d: dict, data_dir: Path | None) -> dict:
    from . import provenance
    out = {}
    cache_folder = (Path(data_dir) / (d.get("gse") or d["id"])) if data_dir else None
    for sample in d.get("samples") or []:
        for f in sample.get("files") or []:
            s = str(f)
            if "://" not in s:
                p = Path(s.split("#member=")[0])
                if p.is_file():
                    out[s] = provenance.sha256(p)
                elif p.is_dir():
                    out[s] = [
                        (str(sub.relative_to(p)), provenance.sha256(sub))
                        for sub in sorted(p.rglob("*")) if sub.is_file()
                    ]
            elif cache_folder is not None:
                local_c = cache_folder / Path(s.split("#member=")[0]).name
                if local_c.is_file():
                    out[s] = provenance.sha256(local_c)
    return out


def _stage_inputs(project, d: dict, ctx: dict, design=None):
    """Use identical input and code identities for shared objects and stage recovery."""
    from . import provenance

    settings = prefix_settings(project, d, ctx, design)
    params = d.get("params") or {}
    settings.pop("steps")
    hashes = settings.pop("adhoc_sha", {})
    settings.pop("params")
    settings.pop("design")
    spatial = d["recipe"] == "spatial_condition"
    slots = [("loaded", None), ("qc", "qc")]
    if not spatial:
        slots.append(("doublets", "doublets"))
    slots.append(("normalized", "normalize"))
    if not spatial:
        slots.append(("integrated", "integration"))
    slots.append(("annotated", execution.domain_step(d) if spatial else "annotation"))
    stages = []
    for stage, slot in slots:
        card = _card(d, slot, design) if slot else None
        code = hashes.get(slot) if card == "adhoc" else provenance.card_version(methods.get(card)) if card else None
        param = (execution.resolve_spatial_domain_params(d) or None) if (spatial and stage == "annotated") else params.get(slot)
        m_hash = (
            _marker_fingerprint((param or {}).get("markers"))
            if stage == "annotated" and isinstance(param, dict)
            else None
        )
        stages.append((stage, [card, code, param, m_hash, design if stage == "integrated" else None]))
    settings["samples"] = d.get("samples") or []
    data_dir = ctx.get("data_dir")
    settings["data_dir"] = str(Path(data_dir).resolve()) if data_dir else ""
    settings["local_input_hashes"] = _input_hashes(d, data_dir)
    settings["schema"] = 3
    return stages, settings


def _checkpoint_runner(project, d: dict, ctx: dict, design=None):
    if not (ctx.get("checkpoint") or ctx.get("resume")):
        return None
    stages, settings = _stage_inputs(project, d, ctx, design)
    params = d.get("params") or {}
    share_enabled = ctx.get("share", True) is not False and params.get("share", True) is not False
    return shared.Checkpoints(
        project, d["id"], stages, settings,
        bool(ctx.get("checkpoint")), bool(ctx.get("resume")), share=share_enabled,
    )


def _stage(checkpoint, name: str, fn):
    return checkpoint.run(name, fn) if checkpoint else fn()


def _shared_start(project, d: dict, ctx: dict, design=None):
    """(adata or None, sig, settings): the shared object for this block's settings, if stored."""
    if ctx.get("share") is False or (d.get("params") or {}).get("share") is False:
        return None, None, None
    stages, settings = _stage_inputs(project, d, ctx, design)
    settings["stages"] = stages
    sig = shared.signature(settings)
    if ctx.get("checkpoint") and not ctx.get("resume"):
        return None, sig, settings
    return shared.restore(project, d["id"], "annotated", sig, min_schema=settings.get("schema")), sig, settings


def run_step_card(project, d: dict, step: str, card_id: str | None, adata, dataset: str, **params):
    """Execute one pipeline step via adhoc.run when card == 'adhoc', otherwise methods.run."""
    if card_id == "adhoc":
        from . import adhoc
        return adhoc.run(project, step, adata, dataset=dataset, **params)
    if step == "deconvolution" and params.get("reference") is not None:
        from .provenance import RuntimeValue

        ref_id = ((d.get("params") or {}).get("deconvolution") or {}).get("reference")
        if ref_id and not isinstance(params["reference"], RuntimeValue):
            params["reference"] = RuntimeValue(params["reference"], f"upstream_dataset:{ref_id}")
    return methods.run(card_id, adata, project, dataset=dataset, **params)


def run_adhoc_steps(project, d: dict, adata, skip_steps=(), executed_steps=()):
    """Run any remaining `card: adhoc` steps in plan.yaml (never condition DE) under provenance and notify."""
    from . import adhoc
    ds = d["id"]
    p = d.get("params") or {}
    ran = list(executed_steps)
    for st in d.get("steps") or []:
        sname = st.get("step")
        if st.get("card") == "adhoc" and sname not in skip_steps:
            adata = adhoc.run(project, sname, adata, dataset=ds, **(p.get(sname) or {}))
            if sname not in ran:
                ran.append(sname)
    return adata, ran


def _de_counts(de: dict, padj=0.05, lfc=1.0) -> dict:
    return {ct: {"up": int(((d.padj < padj) & (d.log2FoldChange > lfc)).sum()),
                 "down": int(((d.padj < padj) & (d.log2FoldChange < -lfc)).sum()),
                 "tested": int(d.padj.notna().sum())} for ct, d in de.items()}


def contrast_prefix(project, d: dict, ctx: dict, prepare):
    """Reuse preparation and its figure/table inputs across named comparisons within one run."""
    from . import provenance

    parent = d.get("source_dataset")
    c = d.get("contrast") or {}
    cond_key = c.get("key", "condition")
    if not parent:
        a = prepare()
        if cond_key in a.obs and c.get("reference") and c.get("treated"):
            a = a[a.obs[cond_key].astype(str).isin([str(c["reference"]), str(c["treated"])])].copy()
        return a
    design = _design_choice(project, d["id"], parent)
    prefix_effective = execution.prefix_cache_key_data(
        d,
        seed=ctx.get("seed", 0),
        quick=bool(ctx.get("quick")),
        design=design,
    )
    quick_if_spatial = bool(ctx.get("quick")) and d.get("recipe") in ("sc_condition", "spatial_condition")
    key = (
        parent,
        json.dumps(
            [
                d.get("samples"),
                prefix_effective,
                sorted(user_excluded(project, d["id"], parent)),
                design,
                quick_if_spatial,
            ],
            sort_keys=True,
            default=str,
        ),
    )
    roots = [Path(project) / "results" / rel for rel in ("tables", "figures/plot_data")]
    cache = ctx.setdefault("contrast_prefixes", {})
    if key not in cache:
        before = {p: p.stat().st_mtime_ns for root in roots for p in (root / d["id"]).glob("*.csv")}
        a = prepare()
        files = [
            (root, p)
            for root in roots
            for p in (root / d["id"]).glob("*.csv")
            if before.get(p) != p.stat().st_mtime_ns
        ]
        cache[key] = (a, files, d["id"])
        ctx.setdefault("adata", {}).setdefault(parent, a)
    else:
        a, files, producer = cache[key]
        ctx.setdefault("prefix_sources", {})[d["id"]] = producer
        for root, source in files:
            target = root / d["id"] / source.name
            if target != source:
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(source, target)
                provenance.record_output(
                    project,
                    target,
                    kind="plot_data" if "plot_data" in target.parts else "table",
                )
    if cond_key in a.obs and c.get("reference") and c.get("treated"):
        return a[a.obs[cond_key].astype(str).isin([str(c["reference"]), str(c["treated"])])].copy()
    return a.copy()


def _population_results(project, d: dict, a, group: str) -> dict:
    from .provenance import note_skip, safe_text
    ds, params, c = d["id"], d.get("params") or {}, d["contrast"]
    summary = {"design": a.uns.get("de_design")}
    composition = _card(d, "composition")
    if composition:
        kw = dict(params.get("composition") or {})
        if composition != "adhoc":
            kw = {"covariates": (params.get("de") or {}).get("covariates", ()),
                  "group_key": group, "treated": c["treated"], "reference": c["reference"],
                  "condition_key": c.get("key", "condition"), **kw}
        a = run_step_card(project, d, "composition", composition, a, ds, **kw)
        if "composition_test" in a.uns:
            hits = a.uns["composition_test"].query("padj < 0.05")
            summary["composition_significant"] = list(hits.cell_type)
    if a.uns.get("pseudobulk_de"):
        for step in ("enrichment", "activity"):
            card = _card(d, step)
            if not card:
                continue
            try:
                kw = dict(params.get(step) or {})
                if card != "adhoc":
                    kw["de_key"] = "pseudobulk_de"
                    kw.setdefault("organism", d.get("organism"))
                a = run_step_card(project, d, step, card, a, ds, **kw)
            except Exception as e:  # noqa: BLE001
                _step(project, ds, "11", "failed", card, safe_text(f"{type(e).__name__}: {e}", 120))
                decisions.notify(project, f"{ds}:{step}:failed", f"{card} failed, run went on", safe_text(e, 200),
                                 dataset=ds, step="11")
        for kind in ("gsea", "tf_activity", "pathway_activity"):
            if isinstance(a.uns.get(kind), dict):
                summary[kind] = {str(grp): int(tbl.padj.lt(0.05).sum()) for grp, tbl in a.uns[kind].items()}
    else:
        for name in ("enrichment", "activity"):
            if _card(d, name):
                note_skip(project, ds, name, "no DE statistic")
    return summary


def sc_condition(project, d: dict, ctx: dict) -> dict:
    ds, p = d["id"], d["params"]
    design = _design_choice(project, ds, d.get("source_dataset"))
    if design == "drop":
        nb.upsert_dataset(project, ds, status="excluded", notes="dropped by the user: batch = condition")
        return {"id": ds, "dropped": True}
    ann = dict(p.get("annotation") or {})

    def prepare():
        adata, sig, settings = _shared_start(project, d, ctx, design)
        if adata is None:
            t0 = time.time() - 1
            adata = _sc_prefix(project, d, ctx, design, ann)
            if sig:
                shared.store(project, ds, "annotated", sig, adata, settings, since=t0)
        return adata

    adata = contrast_prefix(project, d, ctx, prepare)
    return _sc_rest(project, d, ctx, adata)


def _sc_prefix(project, d: dict, ctx: dict, design, ann: dict):
    """Download -> QC -> doublets -> normalize -> [integration] -> annotation (shared by topics)."""
    ds, p = d["id"], d.get("params") or {}
    seed = ctx.get("seed", 0)
    cp = _checkpoint_runner(project, d, ctx, design)
    adata = _stage(cp, "loaded", lambda: load_dataset(project, d, ctx["data_dir"], ctx.get("quick", False), seed))
    qc_card = _card(d, "qc")
    if qc_card:
        adata = _stage(cp, "qc", lambda: run_step_card(project, d, "qc", qc_card, adata, ds, **(p.get("qc") or {})))
    if not cp or "qc" not in cp.skip:
        qc_decisions(project, ds)
    dbl_card = _card(d, "doublets")
    if dbl_card:
        try:
            dbl_p = p.get("doublets") if isinstance(p.get("doublets"), dict) else {}
            adata = _stage(cp, "doublets", lambda: run_step_card(project, d, "doublets", dbl_card, adata, ds, **dbl_p))
        except Exception as e:  # noqa: BLE001  contract card: record and go on
            from .provenance import safe_text

            if cp:
                cp.save = False
            _step(project, ds, "01", "failed", dbl_card, safe_text(f"skipped: {e}"))
            decisions.notify(project, f"{ds}:doublets:failed", "Doublet detection failed, run went on",
                             safe_text(e, 200), dataset=ds, step="01")
    norm_card = _card(d, "normalize")
    if norm_card:
        norm_kw = dict(p.get("normalize") or {})
        if norm_card != "adhoc":
            norm_kw.setdefault("seed", seed)
        adata = _stage(cp, "normalized", lambda: run_step_card(project, d, "normalize", norm_card, adata, ds, **norm_kw))
    integ = _card(d, "integration", design)
    if integ:
        int_kw = dict(p.get("integration") or {}) if isinstance(p.get("integration"), dict) else {}
        if integ != "adhoc":
            int_kw.setdefault("batch_key", "batch")
            int_kw.setdefault("seed", seed)
        adata = _stage(cp, "integrated", lambda: run_step_card(project, d, "integration", integ, adata, ds, **int_kw))
        if integ != "adhoc":
            ann.setdefault("use_rep", "X_pca_harmony" if integ == "harmony_integration" else "X_scVI")
    elif not cp or "integrated" not in cp.skip:
        _step(project, ds, "02", "skip", "", "no integration (see plan steps)")
    ann_card = _card(d, "annotation")
    ann_kw = dict(ann)
    if ann_card != "adhoc":
        ann_kw.setdefault("seed", seed)
    return _stage(cp, "annotated", lambda: run_step_card(project, d, "annotation", ann_card, adata, ds, **ann_kw))


def _sc_rest(project, d: dict, ctx: dict, adata) -> dict:
    """Composition -> pseudobulk DE -> figure: the topic's own part."""
    ds, p, c = d["id"], d["params"], d["contrast"]
    cond_key = c.get("key", "condition")
    with output_group(ds):
        comp = (adata.obs.groupby(["sample", cond_key, "cell_type"], observed=True).size()
                .rename("n_cells").reset_index().rename(columns={cond_key: "condition"}))
        comp["fraction"] = comp["n_cells"] / comp.groupby("sample", observed=True)["n_cells"].transform("sum")
        comp.to_csv(_tables(project, ds) / "composition.csv", index=False)

    de_card = _card(d, "de")
    if de_card == "adhoc":
        raise ValueError(f"{ds}: ad-hoc code is forbidden for condition DE step 'de'")
    if de_card:
        de_p = {"exclude": ["Unassigned"], **(p.get("de") or {})}
        for ck in ("treated", "reference", "condition_key"):
            de_p.pop(ck, None)
        de_p["exclude"] = tuple(de_p["exclude"])
        adata = methods.run(de_card, adata, project, dataset=ds, treated=c["treated"],
                            reference=c["reference"], condition_key=cond_key, **de_p)
    else:
        _step(project, ds, "04", "skip", "", "descriptive only (too few replicates, see plan steps)")
    sc_handled = ("qc", "doublets", "normalize", "integration", "annotation", "de", "composition", "enrichment", "activity")
    sc_adhoc = [st["step"] for st in d.get("steps") or [] if st.get("card") == "adhoc" and st.get("step") in sc_handled]
    adata, adhoc_ran = run_adhoc_steps(project, d, adata, skip_steps=sc_handled, executed_steps=sc_adhoc)
    de = adata.uns.get("pseudobulk_de", {})
    counts = _de_counts(de)
    order = sorted(counts, key=lambda k: counts[k]["up"] + counts[k]["down"], reverse=True)
    reps = adata.obs.groupby(cond_key, observed=True)["sample"].nunique().to_dict()
    frac = (comp.groupby(["condition", "cell_type"], observed=True)["fraction"].mean()
            .unstack(0).round(4))
    summary = {"id": ds, "modality": d["modality"], "n_cells": int(adata.n_obs),
               "n_genes": int(adata.n_vars), "replicates": reps,
               "cell_types": adata.obs["cell_type"].value_counts().to_dict(),
               "mean_fraction": frac.to_dict(), "de": counts, "de_order": order,
               "contrast": c, "excluded": d.get("excluded", []),
               **({"adhoc_steps": adhoc_ran} if adhoc_ran else {})}
    summary.update(_population_results(project, d, adata, "cell_type"))
    ctx.setdefault("adata", {})[ds] = adata
    ctx.setdefault("de", {})[ds] = de
    ctx.setdefault("contrast", {})[ds] = c
    if d.get("source_dataset"):
        ctx["de"].setdefault(d["source_dataset"], de)
        ctx["contrast"].setdefault(d["source_dataset"], c)
    return gate.guard(project, d, summary, sc_figure)  # result checks first (bioflow.gate)


def sc_figure(project, d: dict, summary: dict, name: str | None = None) -> Path:
    from . import plots

    ds, c = d["id"], d["contrast"]
    _step(project, ds, "09", "running", "bioflow.plots")
    P = f"{ds}/"
    order = summary["de_order"]
    fig, ax = layout("ADB;C;EFG", width="double", height_mm=215, height_ratios=[1.1, 1, 1.1],
                     width_ratios=[[1.1, 1, 1.15], None, [1, 1, 0.9]])
    plots.embedding(project, P + "umap", color="cell_type", ax=ax["A"], legend="on_data")
    plots.composition(project, P + "umap", ax=ax["B"])
    plots.dotplot(project, P + "marker_dotplot", ax=ax["C"])
    plots.embedding(project, P + "umap", color="condition", ax=ax["D"], legend="right")
    for k, ct in zip("EF", order[:2]):
        plots.volcano(project, P + f"volcano_{_safe(ct)}", ax=ax[k],
                      title=f"{ct}\n{c['treated']} vs {c['reference']}", label_top=8)
    for k in "EF"[len(order[:2]):]:
        ax[k].set_axis_off()
    if order:
        t = pd.read_csv(_tables(project, ds) / f"de_{_safe(order[0])}.csv").dropna(subset=["padj"])
        plots.sample_expression(project, P + f"pseudobulk_{_safe(order[0])}",
                                genes=list(t.nsmallest(6, "padj")["gene"]), ax=ax["G"])
        ax["G"].tick_params(axis="x", labelrotation=90)
    else:
        ax["G"].set_axis_off()
    out = Path(project) / "results" / "figures" / (name or f"Figure_{ds}")
    save_figure(fig, out)
    n = summary["replicates"]
    reps = ", ".join(f"{k} n = {v}" for k, v in n.items())
    cap = (f"a, UMAP of {summary['n_cells']:,} cells after QC, coloured by cell type (Leiden clusters "
           f"named by marker scores). b, cell-type fractions per sample. c, marker genes per cell type "
           f"(dot size: fraction expressing; colour: mean scaled expression). d, UMAP by condition. "
           f"e–f, pseudobulk DESeq2 ({c['treated']} vs {c['reference']}, samples as replicates; {reps}) "
           f"in the two cell types with most DE genes (padj < 0.05, |log2FC| > 1). "
           f"g, top DE genes of the first, log CPM per sample.")
    if min(n.values(), default=0) < 3:
        cap += " With fewer than three replicates per group the DE results are exploratory."
    out.with_suffix(".caption.md").write_text(cap + "\n", encoding="utf-8")
    _step(project, ds, "09", "done", "bioflow.plots", out.name)
    return out


def _gradient_tertiles(st, g: dict, markers: dict, seed: int):
    import scanpy as sc

    upper = {v.upper(): v for v in st.var_names}
    for zname in (g["high"], g["low"], g.get("readout")):
        if not zname:
            continue
        genes = [upper[x.upper()] for x in markers[zname] if x.upper() in upper]
        sc.tl.score_genes(st, genes, score_name=f"score_{zname}", random_state=seed)
    st.obs[g.get("name", "gradient")] = st.obs[f"score_{g['high']}"] - st.obs[f"score_{g['low']}"]
    labels = {0: g["low"], 1: "Mid", 2: g["high"]}
    st.obs["zone"] = (st.obs.groupby("sample", observed=True)[g.get("name", "gradient")]
                      .transform(lambda v: pd.qcut(v.rank(method="first"), 3, labels=False))
                      .map(labels).astype("category"))
    return st


def spatial_condition(project, d: dict, ctx: dict) -> dict:
    import scanpy as sc

    ds, p, c = d["id"], d["params"], d["contrast"]
    cond_key = c.get("key", "condition")
    seed = ctx.get("seed", 0)
    if _design_choice(project, ds, d.get("source_dataset")) == "drop":
        nb.upsert_dataset(project, ds, status="excluded", notes="dropped by the user")
        return {"id": ds, "dropped": True}
    dom = execution.resolve_spatial_domain_params(d)
    domain_key = dom.get("key") or "domain"
    markers = dom.get("markers")

    def prepare():
        st, sig, settings = _shared_start(project, d, ctx)
        if st is None:
            t0 = time.time() - 1
            cp = _checkpoint_runner(project, d, ctx)
            st = _stage(cp, "loaded", lambda: load_dataset(project, d, ctx["data_dir"], False, seed))
            qc_card = _card(d, "qc")
            if qc_card:
                st = _stage(cp, "qc", lambda: run_step_card(project, d, "qc", qc_card, st, ds, **(p.get("qc") or {})))
            if not cp or "qc" not in cp.skip:
                qc_decisions(project, ds)
            norm_card = _card(d, "normalize")
            if norm_card:
                nkw = dict(p.get("normalize") or {})
                if norm_card != "adhoc":
                    nkw.setdefault("seed", seed)
                st = _stage(cp, "normalized", lambda: run_step_card(project, d, "normalize", norm_card, st, ds, **nkw))
            dom_step = execution.domain_step(d)
            dom_card = _card(d, dom_step)
            dkw = dict(dom)
            if dom_card != "adhoc":
                dkw.setdefault("key", domain_key)
                dkw.setdefault("seed", seed)
            st = _stage(cp, "annotated", lambda: run_step_card(project, d, dom_step, dom_card, st, ds, **dkw))
            if sig:
                shared.store(project, ds, "annotated", sig, st, settings, since=t0)
        n_perms = (p.get("stats") or {}).get("n_perms", 100)
        stats_card = _card(d, "stats")
        if stats_card:
            skw = dict(p.get("stats") or {})
            if stats_card != "adhoc":
                skw.setdefault("cluster_key", domain_key)
                skw.setdefault("library_key", "library_id")
                skw["n_perms"] = 20 if ctx.get("quick") else n_perms
                skw.setdefault("seed", seed)
            st = run_step_card(project, d, "stats", stats_card, st, ds, **skw)
        return st

    st = contrast_prefix(project, d, ctx, prepare)
    stats_card = _card(d, "stats")
    stats_cluster_key = ((p.get("stats") or {}).get("cluster_key") or (domain_key if stats_card != "adhoc" else None)) if stats_card else None
    cross = pd.crosstab(st.obs[domain_key], st.obs[cond_key], normalize="columns")
    confounded = bool((cross.max(axis=1) > 0.2).sum() and
                      ((cross.T / cross.sum(axis=1)).max() > 0.85).mean() > 0.5)
    summary = {"id": ds, "modality": "spatial", "n_spots": int(st.n_obs),
               "sections": st.obs.groupby(cond_key, observed=True)["sample"].nunique().to_dict(),
               "domains": st.obs[domain_key].value_counts().to_dict(),
               "domain_key": domain_key,
               **({"stats_cluster_key": stats_cluster_key} if stats_cluster_key else {}),
               "clusters_follow_condition": confounded, "contrast": c}
    group_key = domain_key
    g = p.get("gradient")
    if g and isinstance(markers, dict):
        _step(project, ds, "06", "running", "gradient tertiles")
        st = _gradient_tertiles(st, g, markers, seed)
        group_key = "zone"
        with output_group(ds):
            xy = pd.DataFrame(st.obsm["spatial"], columns=["x", "y"], index=st.obs_names)
            xy[["zone", "sample", "condition"]] = st.obs[["zone", "sample", "condition"]].values
            save_plot_data(xy, project, "spatial_zones")
            if g.get("readout"):
                zt = (st.obs.groupby(["sample", "condition", "zone"], observed=True)[f"score_{g['readout']}"]
                      .mean().rename("score").reset_index())
                zt["zone"] = pd.Categorical(zt["zone"], [g["high"], "Mid", g["low"]])
                zt = zt.sort_values(["zone", "sample"])
                zt.to_csv(_tables(project, ds) / "readout_by_zone.csv", index=False)
                save_plot_data(zt.rename(columns={"score": "log_cpm"}).assign(gene=zt["zone"].astype(str)),
                               project, "readout_by_zone")
                summary["readout_by_zone"] = (zt.groupby(["zone", "condition"], observed=True)["score"]
                                              .mean().round(4).unstack().to_dict())
        _step(project, ds, "06", "done", "gradient tertiles",
              f"zone = per-section tertile of {g['high']} − {g['low']} score")
    de_card = _card(d, "de")
    if de_card == "adhoc":
        raise ValueError(f"{ds}: ad-hoc code is forbidden for condition DE step 'de'")
    de_group = group_key
    if de_card:
        de_p = {"group_key": group_key, "exclude": ("Unassigned",), **dict(p.get("de") or {})}
        for ck in ("treated", "reference", "condition_key"):
            de_p.pop(ck, None)
        de_p["exclude"] = tuple(de_p["exclude"])
        de_group = de_p["group_key"]
        st = methods.run(de_card, st, project, dataset=ds,
                         treated=c["treated"], reference=c["reference"],
                         condition_key=c.get("key", "condition"),
                         **de_p)
    else:
        _step(project, ds, "04", "skip", "", "descriptive only (too few sections, see plan steps)")
    de = st.uns.get("pseudobulk_de", {})
    summary.update(_population_results(project, d, st, group_key))
    summary["de_group"] = de_group
    summary["de"] = _de_counts(de)
    summary["de_order"] = sorted(summary["de"], key=lambda k: sum(summary["de"][k][x] for x in ("up", "down")),
                                 reverse=True)
    src = p.get("signature_from")
    if src and src in ctx.get("de", {}):
        sde = ctx["de"][src]
        cnt = _de_counts(sde)
        if cnt:
            best = max(cnt, key=lambda k: cnt[k]["up"])
            t = sde[best].dropna(subset=["padj"])
            up = [x for x in t[(t.padj < 0.05) & (t.log2FoldChange > 1)].nsmallest(50, "padj")["gene"]
                  if x in st.var_names]
            if len(up) >= 5:
                sc.tl.score_genes(st, up, score_name="signature", random_state=seed)
                per = st.obs.groupby(["sample", "condition"], observed=True)["signature"].mean()
                per = per.rename("mean_score").reset_index().assign(
                    signature=f"{src} {best} up (n={len(up)})")
                per.to_csv(_tables(project, ds) / "signature_by_section.csv", index=False)
                with output_group(ds):
                    xy = pd.DataFrame(st.obsm["spatial"], columns=["x", "y"], index=st.obs_names)
                    xy["score"] = st.obs["signature"].values
                    xy["sample"] = st.obs["sample"].values
                    save_plot_data(xy, project, "signature_spatial")
                summary["signature"] = {"from": src, "cell_type": best, "n_genes": len(up),
                                        "treated": ctx.get("contrast", {}).get(src, c)["treated"],
                                        "by_condition": per.groupby("condition")["mean_score"].mean()
                                        .round(4).to_dict()}
    sp_handled = ("qc", "normalize", "domains", "annotation", "stats", "de", "composition", "enrichment", "activity")
    sp_adhoc = [s.get("step") for s in d.get("steps") or [] if s.get("card") == "adhoc" and s.get("step") in sp_handled]
    st, adhoc_ran = run_adhoc_steps(project, d, st, skip_steps=sp_handled, executed_steps=sp_adhoc)
    if adhoc_ran:
        summary["adhoc_steps"] = adhoc_ran
    ctx.setdefault("adata", {})[ds] = st
    return gate.guard(project, d, summary, spatial_figure)  # result checks first (bioflow.gate)


def spatial_figure(project, d: dict, summary: dict, name: str | None = None) -> Path:
    from . import plots

    ds, c, g = d["id"], d["contrast"], d["params"].get("gradient")
    cond_key = c.get("key", "condition")
    _step(project, ds, "09", "running", "bioflow.plots")
    Q = f"{ds}/"
    by = {}
    for s in d["samples"]:
        if s.get("excluded"):
            continue
        lv = s.get(cond_key, (s.get("covariates") or {}).get(cond_key))
        by.setdefault(lv, []).append(s["sample"])
    sections = (by.get(c["reference"], [])[:2] + by.get(c["treated"], [])[:2])[:4]
    top = "ABCD"[:len(sections)]
    rows = [top]
    if g:
        rows.append("EFGH"[:len(sections)])
    half = max(1, len(sections) // 2)
    rows.append("I" * half + "J" * (len(sections) - half) if len(sections) > 1 else "IJ")
    fig, ax = layout(";".join(rows), width="double", height_mm=65 * len(rows),
                     height_ratios=[1] * (len(rows) - 1) + [1.1])
    dom_col = (
        ((d.get("params") or {}).get("stats") or {}).get("cluster_key")
        or summary.get("stats_cluster_key")
        or summary.get("domain_key")
        or execution.resolve_spatial_domain_params(d).get("key")
        or "domain"
    )
    for k, smp in zip(top, sections):
        plots.spatial(project, Q + "spatial_clusters", color=dom_col, ax=ax[k],
                      title=f"{smp}\nexpression clusters", where={"sample": smp}, legend=(k == top[-1]))
    if g:
        for k, smp in zip("EFGH", sections):
            plots.spatial(project, Q + "spatial_zones", color="zone", ax=ax[k], title=f"{smp}\n{g.get('name', 'gradient')} tertiles",
                          where={"sample": smp}, legend=(k == "EFGH"[len(sections) - 1]), palette_key="domain")
        if g.get("readout"):
            plots.sample_expression(project, Q + "readout_by_zone", ax=ax["I"],
                                    ylabel=f"{g['readout']} score", italic=False)
        else:
            ax["I"].set_axis_off()
    else:
        plots.composition(project, Q + "spatial_clusters", color=dom_col, ax=ax["I"])
    if summary["de_order"]:
        z = summary["de_order"][0]
        plots.volcano(project, Q + f"volcano_{_safe(z)}", ax=ax["J"],
                      title=f"{z}, {c['treated']} vs {c['reference']}", label_top=8)
    elif summary.get("signature"):
        sg = summary["signature"]
        smp = by.get(c["treated"], sections)[0]
        plots.spatial(project, Q + "signature_spatial", color="score", ax=ax["J"], where={"sample": smp},
                      title=f"{smp}\n{sg['cell_type']} {sg.get('treated', c['treated'])}-up signature", legend="score")
    else:
        ax["J"].set_axis_off()
    out = Path(project) / "results" / "figures" / (name or f"Figure_{ds}")
    save_figure(fig, out)
    n = summary["sections"]
    abc = "abcdefghij"
    k = len(sections)
    rng = lambda a, b: abc[a] if a == b else f"{abc[a]}–{abc[b]}"  # noqa: E731
    cap = f"{rng(0, k - 1)}, Leiden expression clusters per section, named by marker scores."
    if summary.get("clusters_follow_condition"):
        cap += (" On these sections the clusters follow the condition, so they show the global "
                f"{c['treated']} vs {c['reference']} difference rather than anatomical domains.")
    i = k
    if g:
        cap += f" {rng(k, 2 * k - 1)}, per-section tertiles of {g['high']} − {g['low']} score."
        i = 2 * k
        if g.get("readout"):
            cap += f" {abc[i]}, mean {g['readout']} score per tertile, one dot per section."
    else:
        cap += f" {abc[i]}, cluster fractions per section."
    if summary["de_order"]:
        cap += (f" {abc[i + 1]}, pseudobulk DESeq2 within the {summary['de_group']} with most DE genes, "
                f"sections as replicates ({', '.join(f'{k} n = {v}' for k, v in n.items())}).")
    elif summary.get("signature"):
        sg = summary["signature"]
        cap += (f" {abc[i + 1]}, score of the {sg['n_genes']} genes up in {sg.get('treated', c['treated'])} {sg['cell_type']} "
                f"({sg['from']}) on a {c['treated']} section.")
    if min(n.values(), default=0) < 3:
        cap += " Fewer than three sections per group: exploratory."
    out.with_suffix(".caption.md").write_text(cap + "\n", encoding="utf-8")
    _step(project, ds, "09", "done", "bioflow.plots", out.name)
    return out


RECIPES = {"sc_condition": sc_condition, "spatial_condition": spatial_condition}


def run_plan(project, plan: dict, data_dir=None, only=None, quick=False, force=False,
             checkpoint: bool = False, resume: bool = False) -> dict:
    """Execute every dataset block of an approved plan; sc blocks first (spatial may use them)."""
    from . import provenance
    from .project import write_manifest

    prepared = execution.prepare(plan, project, only=only, force=force, quick=quick)
    problems = prepared.problems
    if problems:
        raise ValueError("plan not runnable:\n- " + "\n- ".join(problems))
    project = Path(project)
    nb.init_notebook(project)
    data_dir = Path(data_dir or (Path("/content/data") if Path("/content").exists()
                                 else Path.home() / "bioflow_data"))
    ctx = {"checkpoint": checkpoint, "resume": resume, "seed": plan.get("seed", 0), "data_dir": data_dir,
           "quick": quick, "share": plan.get("share", True)}  # share: false = never store or reuse processed objects
    t0 = time.time()
    blocks = prepared.blocks
    for warning in prepared.warnings:
        print(f"[plan] {warning}")
    outcomes = {b["dataset"]: "not_started" for b in prepared.execution}
    ctx.update(dataset_outcomes=outcomes, prefix_sources={})
    audit = {"dataset_outcomes": outcomes, "prefix_sources": ctx["prefix_sources"]}
    rid = provenance.start_run(project, seed=ctx["seed"], kind="plan", plan=plan,
                               extra={"execution": prepared.execution, "execution_warnings": prepared.warnings,
                                      "quick": quick, "only": only, "force": force, "data_dir": str(data_dir)})
    try:
        from .figures import project_style, use_style
        with use_style(project_style(project)):  # `bioflow report fig style` picks the colour preset
            out = _run_blocks(project, plan, blocks, ctx, only, run_id=rid)
        if plan.get("joint") and not only:
            from .recipes_joint import run_joint
            outcomes["joint"] = "failed"
            joint = run_joint(project, plan, ctx)
            if joint:
                sdir = project / "results" / "summary"
                sdir.mkdir(parents=True, exist_ok=True)
                (sdir / "joint.json").write_text(json.dumps(joint, indent=2, default=str, ensure_ascii=False),
                                                 encoding="utf-8")
                out["joint"] = joint
            outcomes["joint"] = "done"
    except BaseException:
        provenance.finish_run(project, "failed", audit)
        raise
    provenance.finish_run(project, "done", {**audit, "datasets": list(out)})
    write_manifest(project, seed=ctx["seed"], extra={"datasets": list(out), "quick": quick, "run_id": rid,
                                                     "runtime_min": round((time.time() - t0) / 60, 1)})
    nb.log(project, f"bioflow run {rid}: {', '.join(out)} in {(time.time() - t0) / 60:.1f} min")
    msg = decisions.summary_text(project)
    if msg:  # agents relay this to the user; the notebook shows the same items
        print("\n=== decisions for the user ===\n" + msg)
    return out


def _run_blocks(project: Path, plan: dict, blocks: list, ctx: dict, only, run_id: str | None = None) -> dict:
    from . import provenance, quality
    from .execution import release_completed
    out = {}
    for index, d in enumerate(blocks):
        outcomes = ctx.setdefault("dataset_outcomes", {})
        outcomes[d["id"]] = "failed"
        with provenance.dataset(d["id"]):
            try:
                res = _run_block(project, plan, d, ctx)
            except Exception as exc:
                quality.record_attempt(project, run_id, d["id"], quality.contrast_label(d),
                                       provenance.safe_text(f"failed: {type(exc).__name__}: {exc}", 240))
                raise
        quality.record_attempt(project, run_id, d["id"], quality.contrast_label(d),
                               "ok" if res is not None else "paused or dropped", summary=res)
        if res is not None:
            outcomes[d["id"]] = "done"
            out[d["id"]] = res
        release_completed(ctx, blocks[index + 1:], joint=bool(plan.get("joint") and not only))
    return out


def _run_block_inner(project: Path, plan: dict, d: dict, ctx: dict):
    """Execute one dataset block; unexpected exceptions propagate."""
    from . import provenance
    tb = time.time()
    try:
        nb.upsert_dataset(project, d["id"], title=d.get("title", ""), modality=d["modality"],
                          organism=d.get("organism", ""), samples=len(d["samples"]), source=source_name(d["gse"]),
                          url=source_url(d["gse"]),
                          design=f"{d['contrast']['treated']} vs {d['contrast']['reference']}")
        provenance.set_seeds(ctx["seed"])  # per dataset, so --only gives the same numbers as a full run
        res = RECIPES[d["recipe"]](project, d, ctx)
        if res.get("dropped"):
            ctx.setdefault("dataset_outcomes", {})[d["id"]] = "dropped"
            return None
        nb.upsert_dataset(project, d["id"], status="analyzing")
        sdir = project / "results" / "summary"
        sdir.mkdir(parents=True, exist_ok=True)
        (sdir / f"{d['id']}.json").write_text(json.dumps(res, indent=2, default=str, ensure_ascii=False),
                                              encoding="utf-8")
        try:  # results exist; only the report waits if they contradict the hypothesis
            check_hypotheses(project, plan, d, res)
        except DecisionPending as e:
            _paused(project, d["id"], e.decision)
        return res
    finally:
        provenance.sweep(project, since=tb, dataset_id=d["id"])


def _run_block(project: Path, plan: dict, d: dict, ctx: dict):
    """One dataset: its recipe, summary and hypothesis check; every file it wrote is recorded."""
    try:
        return _run_block_inner(project, plan, d, ctx)
    except DecisionPending as e:
        ctx.setdefault("dataset_outcomes", {})[d["id"]] = "paused"
        _paused(project, d["id"], e.decision)
        return None


STEP_OF = {"design": "00", "report": "10"}


def source_name(acc: str) -> str:
    a = str(acc).upper()
    if a.startswith("ST"):
        return "Metabolomics Workbench"
    if a.startswith("PXD"):
        return "PRIDE"
    if a.startswith(("E-MTAB-", "S-BSST")):
        return "BioStudies"
    if a.startswith("TCGA-"):
        return "GDC"
    return "GEO"


def source_url(acc: str) -> str:
    a = str(acc).upper()
    if a.startswith("ST"):
        return f"https://www.metabolomicsworkbench.org/data/DRCCMetadata.php?Mode=Study&StudyID={a}"
    if a.startswith("PXD"):
        return f"https://www.ebi.ac.uk/pride/archive/projects/{a}"
    if a.startswith(("E-MTAB-", "S-BSST")):
        return f"https://www.ebi.ac.uk/biostudies/studies/{a}"
    if a.startswith("TCGA-"):
        return f"https://portal.gdc.cancer.gov/projects/{a}"
    return f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={a}"


def _paused(project, ds: str, q: dict) -> None:
    step = STEP_OF.get(q.get("step"), q.get("step") or "00")
    _step(project, ds, step, "waiting", "decision", q["title"])
    nb.log(project, f"{ds} paused: waiting for the user ({q['title']})")
    print(f"[paused] {ds}: {q['title']}")


def _match_row(df: pd.DataFrame, target: str, cols: tuple[str, ...]) -> pd.DataFrame:
    col = next((c for c in cols if c in df.columns), None)
    if col is None:
        lower_map = {str(c).lower(): c for c in df.columns}
        col = next((lower_map[k] for k in cols if k in lower_map), None)
    if col is None:
        return df.iloc[0:0]
    ser = df[col].astype(str).str.strip()
    exact = df[ser.str.lower() == target.strip().lower()]
    if not exact.empty:
        return exact
    return df[ser.str.lower().str.contains(re.escape(target.strip().lower()), na=False)]


def _pick_num(row: pd.Series, cols: tuple[str, ...]) -> float | None:
    lower_map = {str(c).lower(): c for c in row.index}
    for k in cols:
        if k in lower_map:
            try:
                val = float(row[lower_map[k]])
                if val == val:
                    return val
            except (TypeError, ValueError):
                continue
    return None


def check_hypotheses(project, plan: dict, d: dict, summary: dict) -> None:
    """Evaluate pre-run `hypothesis` and `predictions` items against run outputs.

    Supports measures:
      - `fraction`: scRNA/deconvolved mean cell-type fraction shift
      - `expression`: DE table gene log2FoldChange (optional `alpha`, `min_abs_lfc`)
      - `composition`: `composition_test.csv` cell-type shift & padj
      - `pathway`: `gsea*.csv` / `pathway_activity*.csv` / `tf_activity*.csv` / `ora*.csv` NES/score & padj
    Writes `results/summary/<ds>_predictions.json` and records `decisions.auto` / `decisions.ask`.
    """
    c = d["contrast"]
    specs = [("hypothesis", i, h) for i, h in enumerate(plan.get("hypothesis") or [])]
    specs += [("prediction", i, h) for i, h in enumerate(plan.get("predictions") or [])]
    pred_records: list[dict] = []
    pending_asks: list[tuple[str, str, str]] = []

    for kind, i, h in specs:
        if h.get("dataset") not in (None, d["id"]):
            continue
        measure = h.get("measure", "fraction")
        if measure == "fraction" and d["recipe"] not in ("sc_condition", "bulk_condition"):
            continue
        bulk = d["recipe"] == "bulk_condition"
        if bulk and measure == "fraction" and not summary.get("deconvolution"):
            continue
        want = 1 if h.get("direction", "up") == "up" else -1
        alpha = float(h.get("alpha", 0.05))
        min_lfc = float(h.get("min_abs_lfc", 0.0))
        seen, text = None, ""

        if measure == "fraction":
            fr = (summary.get("deconvolution") or {}).get("mean_fraction", {}) if bulk else summary.get("mean_fraction", {})
            a = fr.get(c["reference"], {}).get(h["cell_type"])
            b = fr.get(c["treated"], {}).get(h["cell_type"])
            if a is not None and b is not None and a != b:
                seen = 1 if b > a else -1
                text = f"{h['cell_type']} fraction {100 * a:.1f}% → {100 * b:.1f}%"
        elif measure == "expression":
            f = _tables(project, d["id"]) / ("de.csv" if bulk else f"de_{_safe(h['cell_type'])}.csv")
            if f.exists():
                t = pd.read_csv(f)
                if "padj" in t.columns and "gene" in t.columns and "log2FoldChange" in t.columns:
                    t = t.dropna(subset=["padj"])
                    row = t[(t["gene"].astype(str) == str(h["gene"])) & (t["padj"] < alpha)]
                    if len(row):
                        lfc = float(row["log2FoldChange"].iloc[0])
                        if abs(lfc) >= min_lfc and lfc != 0:
                            where = "bulk" if bulk else h["cell_type"]
                            seen, text = (1 if lfc > 0 else -1), f"{h['gene']} in {where}: log2FC {lfc:.2f}"
        elif measure == "composition":
            cf = _tables(project, d["id"]) / "composition_test.csv"
            if cf.exists():
                cdf = pd.read_csv(cf)
                sub = _match_row(cdf, str(h["cell_type"]), ("cell_type", "celltype", "group", "population"))
                if not sub.empty:
                    r0 = sub.iloc[0]
                    eff = _pick_num(r0, ("log2foldchange", "logfc", "effect", "diff", "t", "coef"))
                    padj = _pick_num(r0, ("padj", "fdr", "qvalue", "p_val_adj"))
                    sig = True if padj is None else padj < alpha
                    if eff is not None and sig and abs(eff) >= min_lfc and eff != 0:
                        seen = 1 if eff > 0 else -1
                        text = f"{h['cell_type']} composition effect {eff:+.2f}" + (f" (padj={padj:.3g})" if padj is not None else "")
        elif measure == "pathway":
            pname = str(h.get("pathway") or h.get("term") or h.get("gene") or "")
            tdir = _tables(project, d["id"])
            cands = sorted({*tdir.glob("gsea*.csv"), *tdir.glob("pathway_activity*.csv"),
                            *tdir.glob("tf_activity*.csv"), *tdir.glob("ora*.csv")})
            for pf in cands:
                pdf = pd.read_csv(pf)
                sub = _match_row(pdf, pname, ("pathway", "term", "source", "name", "set"))
                if sub.empty:
                    continue
                r0 = sub.iloc[0]
                eff = _pick_num(r0, ("nes", "score", "stat", "log2foldchange", "es"))
                padj = _pick_num(r0, ("padj", "fdr", "qvalue"))
                sig = True if padj is None else padj < alpha
                if eff is not None and sig and abs(eff) >= min_lfc and eff != 0:
                    seen = 1 if eff > 0 else -1
                    text = f"{pname} ({pf.name}) score {eff:+.2f}" + (f" (padj={padj:.3g})" if padj is not None else "")
                    break

        key = f"{d['id']}:{kind}:{i}"
        falsify = str(h.get("falsify_if") or "")
        status = "inconclusive"
        if seen == want:
            status = "supported"
            decisions.auto(project, key, f"{kind.capitalize()} supported: {text}", dataset=d["id"], step="report")
        elif seen is not None and seen != want:
            status = "falsified"
            detail = f"Expected {h.get('direction', 'up')} in {c['treated']} vs {c['reference']}; found {text}."
            if falsify:
                detail += f" Falsification rule: {falsify}"
            pending_asks.append((key, f"Result runs against the {kind}", detail))
        pred_records.append({
            "key": key,
            "kind": kind,
            "measure": measure,
            "expected": h.get("direction", "up"),
            "observed": text or "not significant / absent",
            "status": status,
            "falsify_if": falsify,
        })

    if pred_records:
        out_f = Path(project) / "results" / "summary" / f"{d['id']}_predictions.json"
        out_f.parent.mkdir(parents=True, exist_ok=True)
        out_f.write_text(json.dumps({"dataset": d["id"], "records": pred_records}, indent=2, ensure_ascii=False),
                         encoding="utf-8")

    first_pending: DecisionPending | None = None
    for key, title, detail in pending_asks:
        try:
            decisions.ask(project, key, title,
                          options=[{"id": "report", "label": "Report it as found",
                                    "consequence": "The report states the contradiction and discusses it."},
                                   {"id": "recheck", "label": "Re-check annotation and QC first",
                                    "consequence": "The report waits; the agent reviews cell labels and thresholds."}],
                          recommended="report", dataset=d["id"], step="report", detail=detail)
        except DecisionPending as exc:
            first_pending = first_pending or exc
    if first_pending is not None:
        raise first_pending


def _bulk_condition(project, d, ctx):
    from . import recipes_bulk
    return recipes_bulk.bulk_condition(project, d, ctx)


RECIPES["bulk_condition"] = _bulk_condition


def _omics_condition(project, d, ctx):
    from . import recipes_omics
    return recipes_omics.omics_condition(project, d, ctx)


RECIPES["omics_condition"] = _omics_condition
