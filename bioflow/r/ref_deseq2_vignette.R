# Reference for bioflow verify-official: the DESeq2 vignette's standard analysis (Love, Huber & Anders 2014;
# vignette "Analyzing RNA-seq data with DESeq2", sections "Count matrix input" and "Differential expression
# analysis", optionally "Log fold change shrinkage" with apeglm and "Independent hypothesis weighting")
# on the same counts and samples the card got: DESeqDataSetFromMatrix, DESeq, results(contrast).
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
  tab <- as.data.frame(res)
  if (isTRUE(params$apeglm)) {  # vignette "Log fold change shrinkage": lfcShrink(dds, coef = ..., type = "apeglm")
    resLFC <- lfcShrink(dds, coef = tail(resultsNames(dds), 1), type = "apeglm")
    tab$log2FC_shrunk <- resLFC$log2FoldChange
  }
  if (isTRUE(params$ihw)) {     # vignette "Independent hypothesis weighting": results(dds, filterFun = ihw)
    library(IHW)
    set.seed(as.integer(params$seed))
    resIHW <- results(dds, contrast = c("condition", params$treated, params$reference), alpha = params$alpha,
                      filterFun = ihw)
    tab$padj <- resIHW$padj
  }
  list(tables = list(res = tab), packages = c("DESeq2", if (isTRUE(params$apeglm)) "apeglm", if (isTRUE(params$ihw)) "IHW"))
}
