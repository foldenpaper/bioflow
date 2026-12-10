# Bulk sample QC with the authors' packages: edgeR::filterByExpr keeps genes (Chen, Lun & Smyth 2016);
# DESeq2 blind VST (Love, Huber & Anders 2014) and the PCA of DESeq2::plotPCA (top ntop genes by variance, prcomp);
# stats::hclust (average linkage on 1 - Pearson r) orders the correlation heatmap; rrcov::PcaGrid robust PCA flags
# outlier samples within each condition (Chen et al. 2020, BMC Bioinformatics 21:269); scuttle::perCellQCMetrics
# gives the percentage of counts on gene subsets (mitochondrial, biotypes) per sample.
main <- function(inp, params) {
  suppressPackageStartupMessages({ library(edgeR); library(DESeq2) })
  cnt0 <- round(as.matrix(inp$counts))                        # genes x samples
  group <- factor(as.character(inp$samples$group))
  keep <- filterByExpr(DGEList(cnt0), group = group, min.count = params$min_count,
                       min.total.count = params$min_total_count)
  cnt <- cnt0[keep, , drop = FALSE]
  dds <- DESeqDataSetFromMatrix(cnt, data.frame(row.names = colnames(cnt), group = group), design = ~ 1)
  vsd <- if (nrow(cnt) >= 1000) vst(dds, blind = TRUE) else varianceStabilizingTransformation(dds, blind = TRUE)
  v <- assay(vsd)
  # the PCA of DESeq2:::plotPCA.DESeqTransform, keeping more than two components
  rv <- matrixStats::rowVars(v)
  sel <- order(rv, decreasing = TRUE)[seq_len(min(params$n_top, length(rv)))]
  pca <- prcomp(t(v[sel, , drop = FALSE]))
  k <- min(params$n_pcs, ncol(pca$x))
  hc <- hclust(as.dist(1 - cor(v)), method = "average")
  tables <- list(keep = data.frame(keep = keep, row.names = rownames(inp$counts)),
                 vst = as.data.frame(t(v)),
                 pcs = as.data.frame(pca$x[, seq_len(k), drop = FALSE]))
  pk <- c("edgeR", "DESeq2")
  if (isTRUE(params$rpca)) {
    suppressPackageStartupMessages(library(rrcov))
    out <- setNames(rep(FALSE, ncol(v)), colnames(v))
    for (g in levels(group)) {
      idx <- which(group == g)
      if (length(idx) < params$rpca_min_group) next
      fit <- PcaGrid(t(v[sel, idx, drop = FALSE]), k = params$rpca_k, crit.pca.distances = params$rpca_crit)
      out[idx] <- !fit@flag                                   # flag FALSE = outside the robust cut-offs
    }
    tables$rpca <- data.frame(outlier = out, row.names = names(out))
    pk <- c(pk, "rrcov")
  }
  subsets <- lapply(params$subsets, function(g) rownames(cnt0) %in% g)
  if (length(subsets)) {
    qc <- scuttle::perCellQCMetrics(cnt0, subsets = subsets)
    pc <- as.data.frame(qc)[, paste0("subsets_", names(subsets), "_percent"), drop = FALSE]
    colnames(pc) <- paste0(tolower(names(subsets)), "_percent")
    tables$fractions <- pc
    pk <- c(pk, "scuttle")
  }
  list(tables = tables,
       values = list(pc_variance = as.list(pca$sdev^2 / sum(pca$sdev^2)), hclust_order = as.list(hc$labels[hc$order])),
       packages = pk)
}
