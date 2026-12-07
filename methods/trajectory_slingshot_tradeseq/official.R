# Slingshot (Street et al. 2018) lineages and pseudotime, then tradeSeq (Van den Berge et al. 2020) GAMs and
# association / pattern tests, with the authors' Bioconductor packages slingshot and tradeSeq.
main <- function(inp, params) {
  suppressPackageStartupMessages({ library(slingshot); library(tradeSeq) })
  Z <- as.matrix(inp$Z)
  labels <- as.character(inp$labels)
  end <- if (is.null(params$end_clusters)) NULL else as.character(params$end_clusters)
  set.seed(params$seed)
  sds <- slingshot(Z, clusterLabels = labels, start.clus = params$start_cluster, end.clus = end)
  pt <- slingPseudotime(sds, na = TRUE)
  w <- slingCurveWeights(sds)
  lin <- slingLineages(sds)
  Y <- as.matrix(Matrix::t(inp$Y))               # genes x cells
  # counts -> negative binomial with library-size offset (tradeSeq default);
  # continuous values (e.g. log-normalized) -> Gaussian with no offset
  is_counts <- isTRUE(params$is_counts)
  fit <- if (is_counts) {
    fitGAM(Y, sds = sds, nknots = params$n_knots, verbose = FALSE, sce = TRUE)
  } else {
    fitGAM(Y, sds = sds, nknots = params$n_knots, verbose = FALSE, sce = TRUE,
           family = "gaussian", offset = rep(0, ncol(Y)))
  }
  assoc <- associationTest(fit)
  out <- list(pseudotime = as.data.frame(pt), weights = as.data.frame(w), association = assoc)
  if (length(lin) >= 2) out$pattern <- patternTest(fit)
  list(tables = out, values = list(lineages = lapply(lin, as.character),
                                   family = if (is_counts) "nb" else "gaussian"),
       packages = c("slingshot", "tradeSeq"))
}
