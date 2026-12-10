# DESeq2 (Love, Huber & Anders 2014) with the authors' Bioconductor package, as in the vignette:
# DESeqDataSetFromMatrix(design = ~ covariates + condition), DESeq, results(contrast, alpha), lfcShrink.
main <- function(inp, params) {
  suppressPackageStartupMessages(library(DESeq2))
  cts <- round(as.matrix(inp$counts))                                  # genes x samples
  coldata <- inp$samples
  covs <- as.character(unlist(params$covariates))
  for (cv in as.character(unlist(params$factors))) coldata[[cv]] <- factor(coldata[[cv]])  # others stay numeric
  coldata$condition <- factor(coldata$condition, levels = c(params$reference, params$treated))
  design <- as.formula(paste("~", paste(c(covs, "condition"), collapse = " + ")))
  dds <- DESeqDataSetFromMatrix(countData = cts, colData = coldata, design = design)
  multi <- isTRUE(as.integer(params$n_cpus) > 1L)                     # BiocParallel workers (bioflow_bpparam)
  dds <- if (multi) DESeq(dds, quiet = TRUE, parallel = TRUE, BPPARAM = bioflow_bpparam()) else DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = c("condition", params$treated, params$reference), alpha = params$alpha)
  tab <- as.data.frame(res)
  shrink_type <- ""
  if (isTRUE(params$shrink_lfc)) {
    coef <- tail(resultsNames(dds), 1)                                 # condition_<treated>_vs_<reference>
    shrink_type <- if (requireNamespace("apeglm", quietly = TRUE)) "apeglm" else "normal"
    shr <- if (shrink_type == "apeglm") lfcShrink(dds, coef = coef, type = "apeglm", quiet = TRUE)
           else lfcShrink(dds, contrast = c("condition", params$treated, params$reference), res = res,
                          type = "normal", quiet = TRUE)
    tab$log2FC_shrunk <- shr$log2FoldChange
    tab$lfcSE_shrunk <- shr$lfcSE
  }
  list(tables = list(res = tab, size_factors = data.frame(size_factor = sizeFactors(dds), row.names = colnames(dds))),
       values = list(shrink_type = shrink_type, design = paste(deparse(design), collapse = "")),
       packages = c("DESeq2", if (shrink_type == "apeglm") "apeglm"))
}
