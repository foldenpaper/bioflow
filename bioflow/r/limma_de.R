# limma lmFit + eBayes (Smyth 2004; Ritchie et al. 2015) for bioflow.omics.moderated_t.
main <- function(inp, params) {
  suppressPackageStartupMessages(library(limma))
  y <- t(as.matrix(inp$Y))                       # features x samples; NA allowed (fit on observed samples)
  mask <- t(matrix(as.matrix(inp$mask), nrow = nrow(inp$Y)))
  y[mask == 1] <- NA
  design <- as.matrix(inp$design)
  fit <- eBayes(lmFit(y, design))
  co <- params$coef
  tt <- topTable(fit, coef = co, number = Inf, sort.by = "none", confint = FALSE)
  tt$df_total <- fit$df.total
  tt$s2_prior <- rep(fit$s2.prior, length.out = nrow(tt))
  tt$df_prior <- rep(fit$df.prior, length.out = nrow(tt))
  list(tables = list(tt = tt[, c("logFC", "AveExpr", "t", "P.Value", "df_total", "s2_prior", "df_prior")]),
       packages = "limma")
}
