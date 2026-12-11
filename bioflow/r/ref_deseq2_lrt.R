# Reference for bioflow verify-official: the DESeq2 vignette "Likelihood ratio test" (DESeq(dds, test = "LRT",
# reduced = ...), results(dds)) on every sample the card got, full design ~ covariates + condition, reduced
# ~ covariates.
main <- function(inp, params) {
  suppressPackageStartupMessages(library(DESeq2))
  coldata <- inp$samples
  covs <- as.character(unlist(params$covariates))
  for (cv in covs) coldata[[cv]] <- factor(coldata[[cv]])
  coldata$condition <- factor(coldata[[params$condition]])
  form <- function(t) as.formula(paste("~", if (length(t)) paste(t, collapse = " + ") else "1"))
  dds <- DESeqDataSetFromMatrix(countData = round(as.matrix(inp$counts)), colData = coldata,
                                design = form(c(covs, "condition")))
  dds <- DESeq(dds, test = "LRT", reduced = form(covs), quiet = TRUE)
  res <- results(dds, alpha = params$alpha)
  list(tables = list(res = as.data.frame(res)), packages = "DESeq2")
}
