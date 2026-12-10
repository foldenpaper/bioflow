# Reference for bioflow verify-official: edgeR::filterByExpr on the condition groups (edgeR User's Guide) and
# the DESeq2 vignette QC PCA: blind vst, plotPCA(returnData = TRUE) on the 500 most variable genes, and the
# vignette's sample-to-sample distance heatmap: sampleDists <- dist(t(assay(vsd))) clustered by pheatmap
# (clustering_distance_rows = sampleDists, default clustering_method "complete").
main <- function(inp, params) {
  suppressPackageStartupMessages({ library(edgeR); library(DESeq2) })
  cts <- round(as.matrix(inp$counts))
  group <- factor(inp$samples[[params$condition]])
  keep <- filterByExpr(DGEList(cts), group = group)
  cts <- cts[keep, , drop = FALSE]
  dds <- DESeqDataSetFromMatrix(cts, data.frame(row.names = colnames(cts), condition = group), design = ~ 1)
  vsd <- vst(dds, blind = TRUE)
  pc <- plotPCA(vsd, intgroup = "condition", ntop = 500, returnData = TRUE)
  sampleDists <- dist(t(assay(vsd)))
  hc <- hclust(sampleDists, method = "complete")       # what pheatmap does with clustering_distance_rows
  heat <- data.frame(heatmap_order = match(colnames(vsd), hc$labels[hc$order]) - 1, row.names = colnames(vsd))
  list(tables = list(pcs = pc[, c("PC1", "PC2")], heat = heat, keep = data.frame(kept = rep(TRUE, nrow(cts)), row.names = rownames(cts))),
       packages = c("edgeR", "DESeq2"))
}
