# Slingshot lineages on an existing embedding, then tradeSeq tests along pseudotime.
# Official sources: vignette("vignette", package = "slingshot"), vignette("tradeSeq", package = "tradeSeq"),
#                   vignette("fitGAM", package = "tradeSeq")
suppressPackageStartupMessages({ library(SingleCellExperiment); library(slingshot); library(tradeSeq); library(RColorBrewer) })
P <- list(input = "results/seurat/seurat_annotated.rds", out = "results/trajectory", cell_type = "cell_type",
          keep = NULL,               # cell types of ONE continuous process; never the whole atlas
          reduction = "UMAP", dims = 1:2,   # slingshot's vignette uses PCA or UMAP; curves on a UMAP follow its distortions
          start = NULL,              # required: the biological start, with the reason
          end = NULL, n_genes = 500, nknots = 6, check_k = FALSE, genes = character(0), workers = 1, seed = 7)
P <- modifyList(P, if (length(a <- commandArgs(TRUE))) jsonlite::fromJSON(a[1]) else list())  # Rscript x.R params.json
if (!l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_ALL", "C.UTF-8"))   # a server in the C locale garbles ·, − and Greek letters in figures
dir.create(file.path(P$out, "figures"), recursive = TRUE, showWarnings = FALSE)
fig <- function(name, draw, w = 7, h = 5) for (dev in c("pdf", "png")) {   # only saves; the drawing is the package's own
  f <- file.path(P$out, "figures", paste0(name, ".", dev))
  if (dev == "pdf") pdf(f, w, h) else png(f, w, h, units = "in", res = 200)
  x <- draw(); if (inherits(x, c("ggplot", "patchwork", "Heatmap", "HeatmapList"))) print(x); dev.off()
}
if (is.null(P$start)) stop("set start: the cluster that holds the known beginning of the process")
obj <- readRDS(P$input)
if (inherits(obj, "Seurat")) { hvg <- Seurat::VariableFeatures(obj); sce <- Seurat::as.SingleCellExperiment(obj) } else { sce <- obj; hvg <- rownames(sce) }
if (!is.null(P$keep)) sce <- sce[, sce[[P$cell_type]] %in% P$keep]
cl <- droplevels(factor(sce[[P$cell_type]]))
rd <- reducedDim(sce, P$reduction)[, P$dims]
sds <- slingshot(rd, clusterLabels = cl, start.clus = P$start, end.clus = P$end)
print(slingLineages(sds))
pal <- colorRampPalette(brewer.pal(9, "Set1"))(nlevels(cl))
fig("01_lineages", \() { plot(rd, col = pal[cl], asp = 1, pch = 16, cex = .6); lines(SlingshotDataSet(sds), lwd = 3, type = "lineages", col = "black")
                         legend("topright", levels(cl), col = pal, pch = 16, cex = .7, bty = "n") }, 7, 7)
fig("02_curves", \() { plot(rd, col = pal[cl], asp = 1, pch = 16, cex = .6); lines(SlingshotDataSet(sds), lwd = 3, col = "black") }, 7, 7)

counts <- as.matrix(counts(sce))
counts <- counts[rowSums(counts > 0) >= 10, ]
g <- unique(c(intersect(P$genes, rownames(counts)), head(intersect(hvg, rownames(counts)), P$n_genes)))
pt <- slingPseudotime(sds, na = FALSE); w <- slingCurveWeights(sds)
if (isTRUE(P$check_k)) { set.seed(5); fig("03_evaluateK", \() invisible(evaluateK(counts = counts, sds = SlingshotDataSet(sds), k = 3:10, nGenes = 200, verbose = FALSE)), 12, 4) }
set.seed(P$seed)
fit <- fitGAM(counts = counts, pseudotime = pt, cellWeights = w, genes = g, nknots = P$nknots, verbose = FALSE,
              parallel = P$workers > 1, BPPARAM = if (P$workers > 1) BiocParallel::MulticoreParam(P$workers) else BiocParallel::bpparam())
message("genes converged: ", sum(rowData(fit)$tradeSeq$converged), " of ", nrow(fit))
write_test <- function(res, name) { res$padj <- p.adjust(res$pvalue, "BH"); res <- res[order(res$waldStat, decreasing = TRUE), ]
  write.csv(res, file.path(P$out, paste0(name, ".csv"))); invisible(rownames(res)) }
top <- write_test(associationTest(fit), "associationTest")
startEnd <- write_test(startVsEndTest(fit), "startVsEndTest")
if (ncol(pt) > 1) { top <- write_test(patternTest(fit), "patternTest"); write_test(diffEndTest(fit), "diffEndTest") }
for (gene in head(unique(c(P$genes, top)), 6)) {
  fig(paste0("04_smoother_", make.names(gene)), \() plotSmoothers(fit, counts[g, ], gene = gene), 6, 4)
  fig(paste0("05_genecount_", make.names(gene)), \() plotGeneCount(SlingshotDataSet(sds), counts, gene = gene), 6, 5)
}
saveRDS(list(slingshot = sds, tradeSeq = fit), file.path(P$out, "trajectory.rds"))
writeLines(capture.output(sessionInfo()), file.path(P$out, "sessionInfo_06.txt"))
