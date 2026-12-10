# Reference for bioflow verify-official: the quasi-likelihood pipeline of the edgeR User's Guide and Chen, Lun &
# Smyth (F1000Research 2016): DGEList, filterByExpr, normLibSizes (TMM), estimateDisp, glmQLFit, glmQLFTest, topTags.
main <- function(inp, params) {
  suppressPackageStartupMessages(library(edgeR))
  s <- inp$samples
  covs <- as.character(unlist(params$covariates))
  df <- data.frame(row.names = rownames(s))
  for (cv in covs) df[[cv]] <- factor(s[[cv]])
  df$condition <- factor(s[[params$condition]], levels = c(params$reference, params$treated))
  design <- model.matrix(as.formula(paste("~", paste(c(covs, "condition"), collapse = " + "))), data = df)
  y <- DGEList(counts = round(as.matrix(inp$counts)), group = df$condition)
  keep <- filterByExpr(y, design)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- normLibSizes(y)
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  res <- glmQLFTest(fit, coef = ncol(design))
  list(tables = list(res = topTags(res, n = Inf, sort.by = "none")$table), packages = "edgeR")
}
