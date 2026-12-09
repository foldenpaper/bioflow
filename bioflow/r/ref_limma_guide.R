# Reference for bioflow verify-official: the limma User's Guide linear model on log-scale values
# (lmFit, eBayes, topTable for the condition coefficient), same values and samples as the card.
main <- function(inp, params) {
  suppressPackageStartupMessages(library(limma))
  s <- inp$samples
  covs <- as.character(unlist(params$covariates))
  df <- data.frame(row.names = rownames(s))
  for (cv in covs) df[[cv]] <- factor(s[[cv]])
  df$condition <- factor(s[[params$condition]], levels = c(params$reference, params$treated))
  design <- model.matrix(as.formula(paste("~", paste(c(covs, "condition"), collapse = " + "))), data = df)
  fit <- eBayes(lmFit(as.matrix(inp$values), design))
  list(tables = list(res = topTable(fit, coef = ncol(design), number = Inf, sort.by = "none")), packages = "limma")
}
