# Reference for bioflow verify-official: the DESeq2 vignette's standard analysis (Love, Huber & Anders 2014;
# vignette "Analyzing RNA-seq data with DESeq2", sections "Count matrix input" and "Differential expression
# analysis") on the same counts and samples the card got: DESeqDataSetFromMatrix, DESeq, results(contrast).
main <- function(inp, params) {
  suppressPackageStartupMessages(library(DESeq2))
  cts <- round(as.matrix(inp$counts))
  coldata <- inp$samples
  covs <- as.character(unlist(params$covariates))
  for (cv in covs) coldata[[cv]] <- factor(coldata[[cv]])
  coldata$condition <- factor(coldata[[params$condition]], levels = c(params$reference, params$treated))
  dds <- DESeqDataSetFromMatrix(countData = cts, colData = coldata,
                                design = as.formula(paste("~", paste(c(covs, "condition"), collapse = " + "))))
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = c("condition", params$treated, params$reference), alpha = params$alpha)
  list(tables = list(res = as.data.frame(res)), packages = "DESeq2")
}
