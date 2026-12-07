"""Bulk cards that call the authors' R packages agree with those packages (skipped without R)."""
import numpy as np
import pytest

from bioflow import methods, rcall, toydata


def _need(*pk):
    if rcall.missing(list(pk)):
        pytest.skip(f"R packages {pk} not installed")


def test_bulk_qc_filter_pca_is_deseq2_plotpca(tmp_path):
    _need("edgeR", "DESeq2")
    a = toydata.make_bulk(n_per_group=4)
    out = methods.run("bulk_qc_filter", a, None)
    X = np.asarray(a.X, dtype=float)
    r = tmp_path / "plotpca.R"
    r.write_text(
        "main <- function(inp, params) {\n"
        "  suppressPackageStartupMessages({ library(edgeR); library(DESeq2) })\n"
        "  cnt <- round(as.matrix(inp$counts)); g <- factor(inp$samples$group)\n"
        "  cnt <- cnt[filterByExpr(DGEList(cnt), group = g, min.count = 10, min.total.count = 15), ]\n"
        "  dds <- DESeqDataSetFromMatrix(cnt, data.frame(row.names = colnames(cnt), group = g), ~ 1)\n"
        "  vsd <- varianceStabilizingTransformation(dds, blind = TRUE)\n"
        "  d <- plotPCA(vsd, intgroup = 'group', ntop = 500, returnData = TRUE)\n"
        "  list(tables = list(pc = d[, c('PC1', 'PC2')]), packages = 'DESeq2')\n}\n",
        encoding="utf-8")
    samples = list(a.obs["sample"].astype(str))
    ref = rcall.run_script(r, {"counts": rcall.matrix(X.T, a.var_names, samples, dense=True),
                               "samples": __import__("pandas").DataFrame(
                                   {"group": a.obs["condition"].astype(str).values}, index=samples)},
                           packages=("edgeR", "DESeq2"))["tables"]["pc"].reindex(samples)
    ours = out.obsm["X_pca"][:, :2]
    for j in range(2):  # PCs are defined up to sign
        assert abs(np.corrcoef(ours[:, j], ref.iloc[:, j])[0, 1]) > 0.999
