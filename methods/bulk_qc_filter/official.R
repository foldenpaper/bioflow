# Bulk sample QC with the authors' packages: edgeR::filterByExpr keeps genes (Chen, Lun & Smyth 2016);
# DESeq2 blind VST (Love, Huber & Anders 2014) and the PCA of DESeq2::plotPCA (top ntop genes by variance, prcomp).
main <- function(inp, params) {
  suppressPackageStartupMessages({ library(edgeR); library(DESeq2) })
  cnt <- round(as.matrix(inp$counts))                         # genes x samples
  group <- factor(as.character(inp$samples$group))
  keep <- filterByExpr(DGEList(cnt), group = group, min.count = params$min_count,
                       min.total.count = params$min_total_count)
  cnt <- cnt[keep, , drop = FALSE]
  dds <- DESeqDataSetFromMatrix(cnt, data.frame(row.names = colnames(cnt), group = group), design = ~ 1)
  vsd <- if (nrow(cnt) >= 1000) vst(dds, blind = TRUE) else varianceStabilizingTransformation(dds, blind = TRUE)
  v <- assay(vsd)
  # the PCA of DESeq2:::plotPCA.DESeqTransform, keeping more than two components
  rv <- matrixStats::rowVars(v)
  sel <- order(rv, decreasing = TRUE)[seq_len(min(params$n_top, length(rv)))]
  pca <- prcomp(t(v[sel, , drop = FALSE]))
  k <- min(params$n_pcs, ncol(pca$x))
  list(tables = list(keep = data.frame(keep = keep, row.names = rownames(inp$counts)),
                     vst = as.data.frame(t(v)),
                     pcs = as.data.frame(pca$x[, seq_len(k), drop = FALSE])),
       values = list(pc_variance = as.list(pca$sdev^2 / sum(pca$sdev^2))),
       packages = c("edgeR", "DESeq2"))
}
