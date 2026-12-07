# edgeR quasi-likelihood F-test (Chen, Lun & Smyth 2016; Lun, Chen & Smyth 2016) with the authors' Bioconductor
# package edgeR: TMM normalisation, filterByExpr, estimateDisp, glmQLFit(robust), glmQLFTest on the last design column.
main <- function(inp, params) {
  suppressPackageStartupMessages(library(edgeR))
  y <- DGEList(counts = round(as.matrix(inp$counts)))          # genes x samples
  design <- as.matrix(inp$design)
  keep <- if (isTRUE(params$filter)) filterByExpr(y, design) else rep(TRUE, nrow(y))
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- normLibSizes(y, method = "TMM")
  y <- estimateDisp(y, design, robust = isTRUE(params$robust))
  fit <- glmQLFit(y, design, robust = isTRUE(params$robust))
  qlf <- glmQLFTest(fit, coef = ncol(design))
  tab <- topTags(qlf, n = Inf, sort.by = "none")$table
  list(tables = list(qlf = tab),
       values = list(common_dispersion = y$common.dispersion, n_filtered = sum(!keep),
                     norm_factors = as.list(setNames(y$samples$norm.factors, colnames(y)))),
       packages = "edgeR")
}
