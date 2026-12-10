# Reference for bioflow verify-official: the voom pipeline of the limma User's Guide (RNA-seq chapter) and Law et
# al. 2014 / RNAseq123: DGEList, filterByExpr, normLibSizes (TMM), voom, lmFit, eBayes, topTable.
main <- function(inp, params) {
  suppressPackageStartupMessages({ library(limma); library(edgeR) })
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
  v <- voom(y, design)
  fit <- eBayes(lmFit(v, design))
  list(tables = list(res = topTable(fit, coef = ncol(design), number = Inf, sort.by = "none")), packages = "limma")
}
