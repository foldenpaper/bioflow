# GSVA / ssGSEA with the authors' Bioconductor package GSVA (Haenzelmann et al. 2013; >= 1.50 param API).
main <- function(inp, params) {
  suppressPackageStartupMessages(library(GSVA))
  X <- t(as.matrix(inp$X))                     # genes x samples
  sets <- lapply(inp$sets, as.character)
  if (params$method == "gsva") {
    par <- GSVA::gsvaParam(X, sets, kcdf = params$kcdf, tau = params$tau, maxDiff = isTRUE(params$mx_diff),
                     minSize = 1, maxSize = Inf)
  } else {
    par <- GSVA::ssgseaParam(X, sets, alpha = params$alpha, normalize = isTRUE(params$ssgsea_norm),
                       minSize = 1, maxSize = Inf)
  }
  es <- suppressWarnings(GSVA::gsva(par, verbose = FALSE, BPPARAM = bioflow_bpparam()))
  tabs <- list(scores = as.data.frame(t(es)))
  pk <- "GSVA"
  if (isTRUE(params$limma)) {  # part limma: differential pathway test on the scores, as in the GSVA vignette
    suppressPackageStartupMessages(library(limma))
    smp <- inp$samples
    keep <- smp$condition %in% c(params$treated, params$reference)
    smp <- smp[keep, , drop = FALSE]
    smp$condition <- relevel(factor(smp$condition), ref = params$reference)
    covs <- unlist(params$covariates)
    mod <- model.matrix(as.formula(paste("~", paste(c(covs, "condition"), collapse = " + "))), data = smp)
    fit <- limma::lmFit(es[, rownames(smp), drop = FALSE], mod)
    fit <- limma::eBayes(fit, trend = isTRUE(params$limma_trend))
    tt <- limma::topTable(fit, coef = paste0("condition", params$treated), number = Inf, sort.by = "P")
    tabs$limma <- tt
    pk <- c(pk, "limma")
  }
  list(tables = tabs, packages = pk)
}
