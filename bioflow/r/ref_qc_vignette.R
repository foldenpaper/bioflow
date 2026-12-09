# Reference for bioflow verify-official: edgeR::filterByExpr on the condition groups (edgeR User's Guide) and
# the DESeq2 vignette QC PCA: blind vst, plotPCA(returnData = TRUE) on the 500 most variable genes.
main <- function(inp, params) {
  suppressPackageStartupMessages({ library(edgeR); library(DESeq2) })
  cts <- round(as.matrix(inp$counts))
  group <- factor(inp$samples[[params$condition]])
  keep <- filterByExpr(DGEList(cts), group = group)
  cts <- cts[keep, , drop = FALSE]
  dds <- DESeqDataSetFromMatrix(cts, data.frame(row.names = colnames(cts), condition = group), design = ~ 1)
  vsd <- vst(dds, blind = TRUE)
  pc <- plotPCA(vsd, intgroup = "condition", ntop = 500, returnData = TRUE)
  list(tables = list(pcs = pc[, c("PC1", "PC2")], keep = data.frame(kept = rep(TRUE, nrow(cts)), row.names = rownames(cts))),
       packages = c("edgeR", "DESeq2"))
}
