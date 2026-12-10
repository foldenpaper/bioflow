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


DESEQ2_REF = """main <- function(inp, params) {
  suppressPackageStartupMessages(library(DESeq2))
  cnt <- round(as.matrix(inp$counts))
  cd <- data.frame(row.names = colnames(cnt),
                   condition = factor(inp$samples$condition, levels = c(params$reference, params$treated)))
  dds <- DESeq(DESeqDataSetFromMatrix(cnt, cd, ~ condition), quiet = TRUE)
  list(tables = list(res = as.data.frame(results(dds, name = resultsNames(dds)[2], alpha = 0.05))),
       packages = "DESeq2")
}
"""


@pytest.mark.parametrize("n,seed,lfc", [(3, 2, 1.5), (6, 7, 0.8)])
def test_pydeseq2_matches_r_deseq2(tmp_path, n, seed, lfc):
    """The PyDESeq2 fallback of bulk_deseq2 agrees with R DESeq2 on simple designs (2026-12-10: R is the default)."""
    _need("DESeq2", "edgeR")
    pytest.importorskip("pydeseq2")
    import pandas as pd
    a = methods.run("bulk_qc_filter", toydata.make_bulk(n_per_group=n, seed=seed, lfc=lfc), None)
    py = methods.run("bulk_deseq2", a.copy(), None, treated="IR", reference="Sham", backend="python",
                     shrink_lfc=False).uns["bulk_de"].set_index("gene")
    r_file = tmp_path / "deseq2.R"
    r_file.write_text(DESEQ2_REF, encoding="utf-8")
    s = list(a.obs_names)
    ref = rcall.run_script(r_file, {"counts": rcall.matrix(np.asarray(a.layers["counts"]).T, a.var_names, s, dense=True),
                                    "samples": pd.DataFrame({"condition": a.obs["condition"].astype(str).values}, index=s)},
                           {"treated": "IR", "reference": "Sham"}, packages=("DESeq2",))["tables"]["res"]
    j = py.join(ref, rsuffix="_R", how="inner")
    assert len(j) == len(py)
    assert np.abs(j["log2FoldChange"] - j["log2FoldChange_R"]).max() < 0.05
    assert np.corrcoef(np.log10(j["pvalue"]), np.log10(j["pvalue_R"]))[0, 1] > 0.99
    assert ((j["padj"] < 0.05) == (j["padj_R"] < 0.05)).mean() > 0.98


def test_music_recovers_planted_fractions():
    _need("MuSiC", "SingleCellExperiment")
    a = methods.run("bulk_qc_filter", toydata.make_bulk(n_per_group=4), None)
    ref = toydata.make_sc(cells_per_sample=150)
    ref.obs["cell_type"] = ref.obs["true_cell_type"]
    out = methods.run("bulk_deconvolution_music", a, None, reference=ref)
    F = out.obsm["cell_fractions"]
    truth = out.obs[[f"frac_{c}" for c in F.columns]].to_numpy()
    assert np.corrcoef(truth.ravel(), F.to_numpy().ravel())[0, 1] > 0.95
    assert np.allclose(F.sum(axis=1), 1.0, atol=1e-6)
    one = ref[ref.obs["sample"] == ref.obs["sample"].iloc[0]].copy()
    with pytest.raises(ValueError, match="subjects"):
        methods.run("bulk_deconvolution_music", a, None, reference=one)


def test_ora_scipy_fallback_matches_clusterprofiler():
    """Without clusterProfiler the ORA card falls back to the same test with enricher's conventions; both must agree."""
    _need("clusterProfiler")
    import importlib.util
    import pandas as pd
    spec = importlib.util.spec_from_file_location("ora_run", methods.get("ora_hypergeom")["_dir"] / "run.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    rng = np.random.default_rng(3)
    universe = [f"g{i}" for i in range(400)]
    net = pd.DataFrame([(f"S{j}", g) for j in range(25) for g in rng.choice(universe[:300], 4 + j * 3, replace=False)],
                       columns=["source", "target"]).drop_duplicates()
    hits = {"up": sorted(rng.choice(universe[:120], 40, replace=False)), "down": sorted(rng.choice(universe, 15, replace=False))}
    r, used = m._enricher(net, universe, hits, 3, "clusterProfiler")
    py = m._enricher_scipy(net, universe, hits, 3)
    assert used == "clusterProfiler"
    key = ["ID", "direction"]
    j = py.merge(r, on=key, suffixes=("", "_R"))
    assert len(j) == len(py) == len(r)
    for c in ("Count", "GeneRatio", "BgRatio"):
        assert (j[c].astype(str) == j[f"{c}_R"].astype(str)).all(), c
    assert np.allclose(j["pvalue"], j["pvalue_R"], rtol=1e-6) and np.allclose(j["p.adjust"], j["p.adjust_R"], rtol=1e-6)


def test_bulk_deseq2_defaults_to_r_deseq2():
    """User decision 2026-12-10: with R + DESeq2 installed the card runs the official R package."""
    _need("DESeq2", "edgeR")
    a = methods.run("bulk_qc_filter", toydata.make_bulk(n_per_group=3), None)
    out = methods.run("bulk_deseq2", a, None, treated="IR", reference="Sham")
    assert out.uns["deseq2_backend"] == "r"
    t = out.uns["bulk_de"]
    assert t.attrs["backend"].startswith("DESeq2 ")
    assert {"log2FoldChange", "pvalue", "padj", "log2FC_shrunk"} <= set(t.columns)
