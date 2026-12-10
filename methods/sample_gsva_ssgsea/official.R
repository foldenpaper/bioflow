# GSVA / ssGSEA with the authors' Bioconductor package GSVA (Haenzelmann et al. 2013; >= 1.50 param API).
main <- function(inp, params) {
  suppressPackageStartupMessages(library(GSVA))
  X <- t(as.matrix(inp$X))                     # genes x samples
  sets <- lapply(inp$sets, as.character)
  if (params$method == "gsva") {
    par <- gsvaParam(X, sets, kcdf = params$kcdf, tau = params$tau, maxDiff = isTRUE(params$mx_diff),
                     minSize = 1, maxSize = Inf)
  } else {
    par <- ssgseaParam(X, sets, alpha = params$alpha, normalize = isTRUE(params$ssgsea_norm),
                       minSize = 1, maxSize = Inf)
  }
  es <- suppressWarnings(gsva(par, verbose = FALSE, BPPARAM = bioflow_bpparam()))
  list(tables = list(scores = as.data.frame(t(es))), packages = "GSVA")
}
