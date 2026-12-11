# Wilcoxon rank-sum DE for large cohorts, the way Li, Ge, Peng, Li & Li (Genome Biol 2022) published it
# (rpubs.com/LiYumei/806213): DGEList(counts, group), filterByExpr(y), calcNormFactors(TMM), cpm(y), per-gene
# wilcox.test, p.adjust(method = "fdr"), log2 fold change of mean CPM. Log-scale values (proteomics,
# metabolomics) skip the edgeR steps and are tested as they are.
main <- function(inp, params) {
  suppressPackageStartupMessages(library(edgeR))
  grp <- factor(as.character(unlist(inp$samples$condition)), levels = c(params$reference, params$treated))
  counts <- isTRUE(params$counts)
  M <- as.matrix(inp$values)                                   # genes x samples
  if (counts) {
    y <- DGEList(counts = round(M), group = grp)
    keep <- if (isTRUE(params$filter)) filterByExpr(y) else rep(TRUE, nrow(y))
    y <- y[keep, , keep.lib.sizes = FALSE]
    y <- calcNormFactors(y, method = "TMM")
    X <- cpm(y)
  } else {
    keep <- rep(TRUE, nrow(M))
    X <- M
  }
  tr <- grp == params$treated
  rf <- grp == params$reference
  tests <- lapply(seq_len(nrow(X)), function(i) stats::wilcox.test(X[i, tr], X[i, rf]))
  p <- vapply(tests, function(t) t$p.value, numeric(1))
  w <- vapply(tests, function(t) unname(t$statistic), numeric(1))
  fdr <- stats::p.adjust(p, method = "fdr")
  lfc <- if (counts) log2(rowMeans(X[, tr, drop = FALSE]) / rowMeans(X[, rf, drop = FALSE]))
         else rowMeans(X[, tr, drop = FALSE]) - rowMeans(X[, rf, drop = FALSE])
  res <- data.frame(row.names = rownames(X), W = w, pvalue = p, padj = fdr, log2FoldChange = lfc,
                    baseMean = rowMeans(X))
  list(tables = list(res = res), values = list(n_filtered = sum(!keep), n1 = sum(tr), n2 = sum(rf)),
       packages = c("edgeR", "stats"))
}
