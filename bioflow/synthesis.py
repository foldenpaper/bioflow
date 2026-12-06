"""Combine independent cohorts with matching population, contrast and assay modality."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from . import enrich, plan, provenance

_MIN_STOUFFER_HALF_P = 1e-16  # caps single-study |z_i| <= 8.21 so float underflow (p=0) stays finite


def _canonical_species(org: str) -> str:
    try:
        canon = enrich.organism_name(org)
        return {"human": "homo sapiens", "mouse": "mus musculus", "rat": "rattus norvegicus"}.get(canon, canon)
    except ValueError:
        return str(org).strip().lower()


def pool(frame: pd.DataFrame) -> dict:
    """Combine two-sided study tests or estimates on a common log2 fold-change scale."""
    from statsmodels.stats.meta_analysis import combine_effects

    y = frame["log2FoldChange"].to_numpy(float)
    n = len(y)
    se = frame.get("lfcSE", pd.Series(np.nan, index=frame.index)).to_numpy(float)
    if np.isfinite(se).all() and (se > 0).all():
        with np.errstate(invalid="ignore", divide="ignore"):
            fit = combine_effects(y, se**2, method_re="dl")
        if fit.tau2 <= 0:
            effect, stderr = float(fit.mean_effect_fe), float(fit.sd_eff_w_fe)
        else:
            effect, stderr = float(fit.mean_effect_re), float(fit.sd_eff_w_re)
        z = float(effect / stderr) if stderr > 0 else 0.0
        q = max(0.0, float(fit.q))
        result = dict(
            method="DL",
            log2FoldChange=effect,
            lfcSE=stderr,
            ci_low=effect - 1.96 * stderr,
            ci_high=effect + 1.96 * stderr,
            Q=q,
            I2=max(0.0, 1.0 - (n - 1) / q) if q > 0 else 0.0,
        )
    else:
        if "pvalue" not in frame.columns:
            raise ValueError("signed Stouffer needs lfcSE or a valid unadjusted p-value from each cohort")
        p = frame["pvalue"].to_numpy(float)
        if not np.isfinite(p).all() or np.any((p < 0) | (p > 1)):
            raise ValueError("signed Stouffer needs a valid unadjusted p-value from each cohort")
        signed = np.sign(y) * stats.norm.isf(np.clip(p / 2.0, _MIN_STOUFFER_HALF_P, 0.5))
        rep_cols = {"n_samples_treated", "n_samples_reference"}
        if rep_cols <= set(frame.columns):
            nt = pd.to_numeric(frame["n_samples_treated"], errors="coerce").to_numpy(float)
            nr = pd.to_numeric(frame["n_samples_reference"], errors="coerce").to_numpy(float)
            if np.isfinite(nt).all() and np.isfinite(nr).all() and np.all(nt + nr > 0):
                weights = np.sqrt(nt + nr)
            else:
                weights = np.ones(n, dtype=float)
        else:
            weights = np.ones(n, dtype=float)
        denom = float(np.linalg.norm(weights))
        z = float(np.dot(weights, signed) / denom) if denom > 0 else 0.0
        result = dict(
            method="signed Stouffer",
            log2FoldChange=np.nan,
            lfcSE=np.nan,
            ci_low=np.nan,
            ci_high=np.nan,
            Q=np.nan,
            I2=np.nan,
        )
    same = 0 if z == 0 else int(np.sum(np.sign(y) == np.sign(z)))
    return dict(
        result,
        z=z,
        pvalue=float(2.0 * stats.norm.sf(abs(z))),
        n_datasets=n,
        n_consistent_direction=same,
        direction_concordance=same / n,
    )


def synthesize(project, orthologs=None) -> Path:
    from . import genes as G
    from .project import program_of
    project = Path(project)
    doc = plan.load(project)
    frames = []
    mapping = None
    auto_orthologs = isinstance(orthologs, str) and orthologs.strip().lower() == "auto"
    if orthologs and not auto_orthologs:
        cross = pd.read_csv(orthologs)
        if not {"mouse", "human"} <= set(cross.columns):
            raise ValueError("ortholog map must contain 'mouse' and 'human' columns")
        cross = cross.dropna(subset=["mouse", "human"])
        if cross["mouse"].duplicated().any() or cross["human"].duplicated().any():
            raise ValueError("ortholog map must contain one-to-one mouse/human pairs")
        mapping = dict(zip(cross["mouse"].astype(str), cross["human"].astype(str), strict=True))
    provenance.start_run(project, kind="synthesis", plan=doc)
    try:
        if orthologs and not auto_orthologs:
            provenance.note_input(orthologs, project=project)
        base_dir = program_of(project).parent
        for d in plan.contrast_blocks(doc):
            ds = d["id"]
            if Path(ds).name != ds or ds in (".", ".."):
                raise ValueError("invalid dataset id")
            c = d.get("contrast") or {}
            if not all(c.get(k) and c[k] != "TODO" for k in ("reference", "treated")):
                raise ValueError(f"{ds}: explicitly specify the contrast")
            org = d.get("organism")
            if not org:
                raise ValueError(f"{ds}: organism required")
            raw_gse = str(d.get("gse") or "").strip()
            base_ds = str(d.get("source_dataset") or ds)
            cohort = base_ds if raw_gse.lower() in ("", "local", "none") else raw_gse
            tdir = project / "results/tables" / ds
            for path in sorted(tdir.glob("de*.csv")) if tdir.is_dir() else []:
                if path.stem in ("de_skipped", "de_design") or (
                    path.stem != "de" and not path.stem.startswith("de_")
                ):
                    continue
                table = pd.read_csv(path)
                if not {"gene", "log2FoldChange"} <= set(table.columns):
                    continue
                rep_cols = ["n_samples_reference", "n_samples_treated"]
                if set(rep_cols) <= set(table.columns):
                    reps_num = table[rep_cols].apply(pd.to_numeric, errors="coerce")
                    if not reps_num.ge(2).all().all():
                        raise ValueError(f"{path}: insufficient biological replicates")
                species = _canonical_species(str(org))
                table = table.copy()
                if species == "mus musculus" and (mapping is not None or auto_orthologs):
                    eff_map = mapping if mapping is not None else G.mouse_to_human_map(table["gene"], base=base_dir)
                    table["gene"] = table["gene"].astype(str).map(eff_map)
                    species = "homo sapiens"
                table = table.dropna(subset=["gene", "log2FoldChange"])
                table["gene"] = table["gene"].astype(str)
                if auto_orthologs and table["gene"].duplicated().any():
                    table = table[~table["gene"].duplicated(keep=False)]
                elif table["gene"].duplicated().any():
                    raise ValueError(f"duplicate genes in {path}")
                provenance.note_input(path, project=project, dataset_id=ds)
                frames.append(
                    table.assign(
                        dataset=ds,
                        cohort=cohort,
                        organism=species,
                        modality=d["modality"],
                        population=path.stem[3:] or "all",
                        reference=c["reference"],
                        treated=c["treated"],
                    )
                )
        keys = ["organism", "modality", "population", "reference", "treated"]
        if not frames:
            raise ValueError("no differential expression tables found")
        data = pd.concat(frames, ignore_index=True)
        records, correlations = [], []
        for group, block in data.groupby(keys):
            labels = dict(zip(keys, group, strict=True))
            if block[["dataset", "cohort"]].drop_duplicates()["cohort"].duplicated().any():
                raise ValueError("multiple datasets identify the same cohort within a comparison")
            wide = block.pivot(index="gene", columns="dataset", values="log2FoldChange")
            correlations.append(
                wide.corr(method="spearman").rename_axis("dataset").reset_index().assign(**labels)
            )
            for gene, rows in block.groupby("gene"):
                if len(rows) > 1:
                    records.append(dict(labels, gene=gene, **pool(rows)))
        if not records:
            raise ValueError("no matching genes from independent cohorts for a common contrast")
        out = pd.DataFrame(records)
        out["padj"] = out.groupby(keys)["pvalue"].transform(enrich.bh)
        folder = project / "results/tables/_synthesis"
        plot = project / "results/figures/plot_data/_synthesis"
        for dest, frame in (
            (folder / "meta_de.csv", out),
            (plot / "meta_forest.csv", data),
            (plot / "concordance_matrix.csv", pd.concat(correlations, ignore_index=True)),
        ):
            dest.parent.mkdir(parents=True, exist_ok=True)
            frame.to_csv(dest, index=False)
            provenance.record_output(project, dest, dataset_id="_synthesis")
    except BaseException:
        provenance.finish_run(project, "failed")
        raise
    provenance.finish_run(project, "done")
    return folder / "meta_de.csv"
