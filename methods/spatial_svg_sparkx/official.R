# SPARK-X (Zhu, Sun & Zhou, Genome Biology 2021) with the authors' R package SPARK (github xzhoulab/SPARK).
# One sparkx() call per tissue section; sections are combined with SPARK's Cauchy combination (ACAT).
main <- function(inp, params) {
  suppressPackageStartupMessages(library(SPARK))
  counts <- Matrix::t(inp$X)                     # genes x spots
  loc <- as.matrix(inp$coords)
  sec <- as.character(inp$section)
  covs <- if (is.null(inp$covariates)) NULL else as.matrix(inp$covariates)
  per <- list()
  for (s in unique(sec)) {
    m <- which(sec == s)
    r <- sparkx(counts[, m, drop = FALSE], loc[m, , drop = FALSE],
                X_in = if (is.null(covs)) NULL else covs[m, , drop = FALSE],
                numCores = 1, option = "mixture", verbose = FALSE)
    p <- setNames(rep(1, nrow(counts)), rownames(counts))
    p[rownames(r$res_mtest)] <- r$res_mtest$combinedPval
    per[[s]] <- p
  }
  P <- do.call(cbind, per)
  comb <- if (ncol(P) > 1) apply(P, 1, SPARK:::ACAT) else P[, 1]
  list(tables = list(res = data.frame(pval = comb, padj = p.adjust(comb, method = "BY"),
                                      row.names = rownames(counts))),
       values = list(n_sections = ncol(P)), packages = "SPARK")
}
