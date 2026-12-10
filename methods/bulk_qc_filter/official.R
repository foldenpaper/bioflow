# Bulk sample QC with the authors' packages: edgeR::filterByExpr keeps genes (Chen, Lun & Smyth 2016);
# DESeq2 blind VST (Love, Huber & Anders 2014) and the PCA of DESeq2::plotPCA (top ntop genes by variance, prcomp);
# the sample-to-sample heatmap of the DESeq2 vignette (dist on the blind VST, hclust complete as pheatmap does);
# rrcov::PcaGrid robust PCA flags outlier samples with the protocol of Chen et al. 2020 (BMC Bioinformatics 21:269:
# genes with >= 10 reads in total, blind rlog, all samples together, PcaGrid k = 2); scuttle::perCellQCMetrics
# gives the percentage of counts on gene subsets (mitochondrial, biotypes) per sample.
main <- function(inp, params) {
  suppressPackageStartupMessages({ library(edgeR); library(DESeq2) })
  cnt0 <- round(as.matrix(inp$counts))                        # genes x samples
  group <- factor(as.character(inp$samples$group))
  keep <- filterByExpr(DGEList(cnt0), group = group, min.count = params$min_count,
                       min.total.count = params$min_total_count)
  cnt <- cnt0[keep, , drop = FALSE]
  cd <- data.frame(row.names = colnames(cnt0), group = group)
  dds <- DESeqDataSetFromMatrix(cnt, cd, design = ~ 1)
  vsd <- if (nrow(cnt) >= 1000) vst(dds, blind = TRUE) else varianceStabilizingTransformation(dds, blind = TRUE)
  v <- assay(vsd)
  # the PCA of DESeq2:::plotPCA.DESeqTransform, keeping more than two components
  rv <- matrixStats::rowVars(v)
  sel <- order(rv, decreasing = TRUE)[seq_len(min(params$n_top, length(rv)))]
  pca <- prcomp(t(v[sel, , drop = FALSE]))
  k <- min(params$n_pcs, ncol(pca$x))
  # DESeq2 vignette, "Heatmap of the sample-to-sample distances": dist(t(assay(vsd))) clustered by pheatmap,
  # whose default is hclust(method = "complete")
  hc <- hclust(dist(t(v)), method = "complete")
  tables <- list(keep = data.frame(keep = keep, row.names = rownames(inp$counts)),
                 vst = as.data.frame(t(v)),
                 pcs = as.data.frame(pca$x[, seq_len(k), drop = FALSE]),
                 dist = as.data.frame(as.matrix(dist(t(v)))))
  # expression distribution per sample (stats::density on the VST, 256 points on one shared grid)
  rng <- range(v)
  dens <- lapply(colnames(v), function(sm) {
    d <- density(v[, sm], n = 256, from = rng[1], to = rng[2])
    data.frame(sample = sm, x = d$x, y = d$y)
  })
  tables$density <- do.call(rbind, dens)
  tables$hclust <- data.frame(m1 = hc$merge[, 1], m2 = hc$merge[, 2], height = hc$height)
  tables$hclust_labels <- data.frame(label = hc$labels, row.names = NULL)
  pk <- c("edgeR", "DESeq2")
  if (isTRUE(params$embed) && ncol(v) >= 6) {
    # UMAP (uwot) and t-SNE (Rtsne) of the same genes as the PCA; small cohorts need small neighbourhoods
    x <- t(v[sel, , drop = FALSE])
    n <- nrow(x)
    perp <- min(params$tsne_perplexity, floor((n - 1) / 3))
    nn <- min(params$umap_neighbors, n - 1)
    set.seed(params$seed)
    ts <- Rtsne::Rtsne(x, dims = 2, perplexity = perp, pca = TRUE, initial_dims = min(50, n - 1),
                       check_duplicates = FALSE, num_threads = params$n_cpus)
    set.seed(params$seed)
    um <- uwot::umap(x, n_neighbors = nn, min_dist = params$umap_min_dist, n_threads = params$n_cpus)
    tables$embedding <- data.frame(UMAP1 = um[, 1], UMAP2 = um[, 2], tSNE1 = ts$Y[, 1], tSNE2 = ts$Y[, 2],
                                   row.names = rownames(x))
    tables$embedding_params <- data.frame(perplexity = perp, n_neighbors = nn)
    pk <- c(pk, "Rtsne", "uwot")
  }
  if (isTRUE(params$rpca)) {
    suppressPackageStartupMessages(library(rrcov))
    out <- hub <- sdist <- odist <- setNames(rep(NA, ncol(cnt0)), colnames(cnt0))
    cut <- c(NA, NA)
    if (ncol(cnt0) >= params$rpca_min_samples) {
      g <- rowSums(cnt0) >= params$rpca_min_reads
      d2 <- DESeqDataSetFromMatrix(cnt0[g, , drop = FALSE], cd, design = ~ 1)
      m <- assay(if (params$rpca_transform != "vst") rlog(d2, blind = TRUE)
                 else if (nrow(d2) >= 1000) vst(d2, blind = TRUE) else varianceStabilizingTransformation(d2, blind = TRUE))
      fit <- PcaGrid(t(m), k = params$rpca_k, crit.pca.distances = params$rpca_crit)
      out[] <- !fit@flag                                      # flag FALSE = outside the robust cut-offs
      sdist[] <- fit@sd; odist[] <- fit@od; cut <- c(fit@cutoff.sd, fit@cutoff.od)  # the outlier map
      # second opinion, as Chen et al. 2020 ran both: ROBPCA (PcaHubert) with the same k
      hub[] <- !PcaHubert(t(m), k = params$rpca_k, crit.pca.distances = params$rpca_crit)@flag
    }
    tables$rpca <- data.frame(outlier = out, hubert = hub, sd = sdist, od = odist, cutoff_sd = cut[1],
                              cutoff_od = cut[2], row.names = names(out))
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
