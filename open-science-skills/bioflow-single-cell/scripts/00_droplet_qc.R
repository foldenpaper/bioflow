# Before merging samples, one capture lane at a time: empty droplets, ambient RNA, doublets.
# Official sources: vignette("DropletUtils"), vignette("decontX"), vignette("scDblFinder")
# emptyDrops and decontX's background need the RAW (unfiltered) matrix; without it only decontX and scDblFinder run.
suppressPackageStartupMessages({ library(SingleCellExperiment); library(decontX); library(celda); library(scDblFinder) })
P <- list(filtered = "filtered_feature_bc_matrix", raw = NULL, out = "results/droplet_qc", sample = "s1",
          call_cells = FALSE,     # TRUE only when Cell Ranger's own cell calling is not trusted; needs raw
          dbr = NULL,             # expected doublet rate; NULL = scDblFinder's own estimate (about 0.8 % per 1000 cells)
          use_decontx_counts = TRUE, seed = 123)
P <- modifyList(P, if (length(a <- commandArgs(TRUE))) jsonlite::fromJSON(a[1]) else list())  # Rscript x.R params.json
if (!l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_ALL", "C.UTF-8"))   # a server in the C locale garbles ·, − and Greek letters in figures
dir.create(file.path(P$out, "figures"), recursive = TRUE, showWarnings = FALSE)
fig <- function(name, draw, w = 7, h = 5) for (dev in c("pdf", "png")) {   # only saves; the drawing is the package's own
  f <- file.path(P$out, "figures", paste0(name, ".", dev))
  if (dev == "pdf") pdf(f, w, h) else png(f, w, h, units = "in", res = 200)
  x <- draw(); if (inherits(x, c("ggplot", "patchwork", "Heatmap", "HeatmapList"))) print(x); dev.off()
}

read10x <- function(d) { m <- Seurat::Read10X(d); if (is.list(m)) m[["Gene Expression"]] else m }
raw <- if (!is.null(P$raw)) read10x(P$raw)
if (isTRUE(P$call_cells)) {
  library(DropletUtils)
  br.out <- barcodeRanks(raw)
  # DropletUtils has no plotting function: this is the vignette's own base-R code
  # (without its red line: barcodeRanks() in 1.30 no longer returns `fitted`, so the vignette's lines() call draws nonsense)
  fig("01_barcode_ranks", \() {
    plot(br.out$rank, br.out$total, log = "xy", xlab = "Rank", ylab = "Total")
    abline(h = metadata(br.out)$knee, col = "dodgerblue", lty = 2)
    abline(h = metadata(br.out)$inflection, col = "forestgreen", lty = 2)
    legend("bottomleft", lty = 2, col = c("dodgerblue", "forestgreen"), legend = c("knee", "inflection")) }, 6, 6)
  set.seed(100)
  e.out <- emptyDrops(raw)
  is.cell <- e.out$FDR <= 0.01
  print(table(Limited = e.out$Limited, Significant = is.cell))  # a Limited cell that is not Significant: raise niters
  counts <- raw[, which(is.cell)]
} else counts <- read10x(P$filtered)

sce <- SingleCellExperiment(list(counts = as(counts, "CsparseMatrix")))
## Ambient RNA
sce <- if (is.null(raw)) decontX(sce, seed = P$seed) else
  decontX(sce, background = SingleCellExperiment(list(counts = as(raw, "CsparseMatrix"))), seed = P$seed)
umap <- reducedDim(sce, "decontX_UMAP")
fig("02_decontX_clusters", \() plotDimReduceCluster(x = sce$decontX_clusters, dim1 = umap[, 1], dim2 = umap[, 2]), 6, 5)
fig("03_decontX_contamination", \() plotDecontXContamination(sce), 6, 5)
message("median contamination: ", round(median(sce$decontX_contamination), 3))

## Doublets, on the original counts
set.seed(P$seed)
sce <- scDblFinder(sce, dbr = P$dbr)
fig("04_doublet_score", \() hist(sce$scDblFinder.score), 6, 5)
print(table(sce$scDblFinder.class))

keep <- sce$scDblFinder.class == "singlet"
m <- if (isTRUE(P$use_decontx_counts)) round(decontXcounts(sce)) else counts(sce)   # as the decontX vignette hands over to Seurat
obj <- SeuratObject::CreateSeuratObject(counts = m[, keep], project = P$sample)
obj$sample <- P$sample
obj$decontX_contamination <- sce$decontX_contamination[keep]
saveRDS(obj, file.path(P$out, paste0(P$sample, "_clean.rds")))
write.csv(as.data.frame(colData(sce)), file.path(P$out, paste0(P$sample, "_cells.csv")))
writeLines(capture.output(sessionInfo()), file.path(P$out, "sessionInfo_00.txt"))
