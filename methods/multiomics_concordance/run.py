"""Compare directional fold changes between two matched-contrast omics differential tables."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

from bioflow.figures import save_plot_data
from bioflow.project import table_path


def _resolve_de(obj, de_key: str) -> pd.DataFrame:
    for k in (de_key, "de", "bulk_de"):
        if k in obj.uns and isinstance(obj.uns[k], pd.DataFrame):
            return obj.uns[k]
    raise ValueError(f"DE table not found in uns[{de_key!r}]")


def _check_replicates(df: pd.DataFrame) -> None:
    rep_cols = ["n_samples_treated", "n_samples_reference"]
    if set(rep_cols) <= set(df.columns):
        nums = df[rep_cols].apply(pd.to_numeric, errors="coerce")
        if not nums.ge(2).all().all():
            raise ValueError("each differential table requires at least two biological replicates per group")


def _check_contrast(adata, other, treated=None, reference=None) -> dict:
    c1 = adata.uns.get("contrast")
    c2 = other.uns.get("contrast")
    if isinstance(c1, dict) and isinstance(c2, dict) and c1.get("treated") and c1.get("reference"):
        if (c1.get("treated"), c1.get("reference")) != (c2.get("treated"), c2.get("reference")):
            raise ValueError("contrasts must share reference and treated levels")
        return {"treated": str(c1["treated"]), "reference": str(c1["reference"])}
    if c1 is not None and c2 is not None and c1 != c2:
        raise ValueError("contrasts must share reference and treated levels")
    if treated and reference:
        if isinstance(c1, dict) and (c1.get("treated"), c1.get("reference")) != (treated, reference):
            raise ValueError("contrasts must share reference and treated levels")
        if isinstance(c2, dict) and (c2.get("treated"), c2.get("reference")) != (treated, reference):
            raise ValueError("contrasts must share reference and treated levels")
        return {"treated": str(treated), "reference": str(reference)}
    raise ValueError("explicit matching contrast metadata required on both assays")


def run(adata, project=None, other=None, de_key: str = "de", treated=None, reference=None, **params):
    if other is None:
        raise ValueError("provide the matched-condition second assay")
    _check_contrast(adata, other, treated=treated, reference=reference)
    first = _resolve_de(adata, de_key)
    second = _resolve_de(other, de_key)
    _check_replicates(first)
    _check_replicates(second)

    f1 = first[["gene", "log2FoldChange"]].dropna().copy()
    f2 = second[["gene", "log2FoldChange"]].dropna().copy()
    f1["gene"] = f1["gene"].astype(str)
    f2["gene"] = f2["gene"].astype(str)
    if f1["gene"].duplicated().any() or f2["gene"].duplicated().any():
        raise ValueError("duplicate gene identifiers in DE table")

    frame = f1.merge(f2, on="gene", suffixes=("_rna", "_protein"), validate="one_to_one")
    if len(frame) < 3:
        # Case-insensitive fallback (e.g. mouse Ccl2 vs human-cased CCL2) when unambiguous 1-to-1
        u1 = f1.assign(_key=f1["gene"].str.upper())
        u2 = f2.assign(_key=f2["gene"].str.upper())
        if not u1["_key"].duplicated().any() and not u2["_key"].duplicated().any():
            merged_ci = u1.merge(u2[["_key", "log2FoldChange"]], on="_key", suffixes=("_rna", "_protein"))
            frame = merged_ci[["gene", "log2FoldChange_rna", "log2FoldChange_protein"]]
    if len(frame) < 3:
        raise ValueError("at least three shared features required")

    x = pd.to_numeric(frame["log2FoldChange_rna"], errors="coerce")
    y = pd.to_numeric(frame["log2FoldChange_protein"], errors="coerce")
    valid = np.isfinite(x) & np.isfinite(y)
    frame = frame.loc[valid].reset_index(drop=True)
    x, y = x.loc[valid].reset_index(drop=True), y.loc[valid].reset_index(drop=True)
    if len(frame) < 3:
        raise ValueError("at least three finite shared features required")

    frame["quadrant"] = np.select(
        [(x > 0) & (y > 0), (x < 0) & (y < 0), (x > 0) & (y < 0), (x < 0) & (y > 0)],
        ["Concordant_Up", "Concordant_Down", "Discordant_RNA_Up", "Discordant_Prot_Up"],
        default="Zero",
    )
    both = (x != 0) & (y != 0)
    n = int(both.sum())
    if n == 0 or x.nunique() < 2 or y.nunique() < 2:
        raise ValueError("insufficient signed variation")
    adata.uns["multiomics_statistics"] = {
        "n_shared": int(len(frame)),
        "pearson": float(stats.pearsonr(x, y).statistic),
        "spearman": float(stats.spearmanr(x, y).statistic),
        "sign_pvalue": float(stats.binomtest(int((x[both] * y[both] > 0).sum()), n).pvalue),
    }
    adata.uns["multiomics_concordance"] = frame
    if project is not None:
        frame.to_csv(table_path(project, "multiomics_concordance"), index=False)
        pd.DataFrame([adata.uns["multiomics_statistics"]]).to_csv(
            table_path(project, "multiomics_statistics"), index=False
        )
        save_plot_data(frame, project, "multiomics_concordance")
    return adata
