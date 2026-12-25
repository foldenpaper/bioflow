# Name the clusters from marker genes, as in the Seurat tutorial (RenameIdents), and show why.
# Tutorial: https://satijalab.org/seurat/articles/pbmc3k_tutorial , https://satijalab.org/seurat/articles/visualization_vignette
suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })
P <- list(input = "results/seurat/seurat_clustered.rds", out = "results/seurat",
          markers = list(),     # {"B": ["MS4A1","CD79A"], ...}: cite where each marker comes from
          labels = list())      # {"0": "Naive CD4 T", ...}: one per cluster; leave out what the markers do not settle
P <- modifyList(P, if (length(a <- commandArgs(TRUE))) jsonlite::fromJSON(a[1]) else list())  # Rscript x.R params.json
if (!l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_ALL", "C.UTF-8"))   # a server in the C locale garbles ·, − and Greek letters in figures
dir.create(file.path(P$out, "figures"), recursive = TRUE, showWarnings = FALSE)
fig <- function(name, draw, w = 7, h = 5) for (dev in c("pdf", "png")) {   # only saves; the drawing is the package's own
  f <- file.path(P$out, "figures", paste0(name, ".", dev))
  if (dev == "pdf") pdf(f, w, h) else png(f, w, h, units = "in", res = 200)
  x <- draw(); if (inherits(x, c("ggplot", "patchwork", "Heatmap", "HeatmapList"))) print(x); dev.off()
}
obj <- readRDS(P$input)
Idents(obj) <- "seurat_clusters"
g <- lapply(P$markers, intersect, rownames(obj)); g <- g[lengths(g) > 0]
missing <- setdiff(unlist(P$markers), rownames(obj)); if (length(missing)) message("not measured: ", toString(missing))
fig("10_dotplot_by_cluster", \() DotPlot(obj, features = g[!duplicated(g)]) + RotatedAxis(), 14, 5)
if (length(P$labels)) {
  ids <- setNames(levels(obj), levels(obj))
  ids[] <- paste("Unassigned", names(ids))
  ids[names(P$labels)] <- unlist(P$labels)
  obj <- RenameIdents(obj, ids)
  obj$cell_type <- Idents(obj)
  fig("11_umap_cell_type", \() DimPlot(obj, reduction = "umap", label = TRUE, pt.size = 0.5) + NoLegend(), 7, 6)
  fig("12_dotplot_by_cell_type", \() DotPlot(obj, features = unique(unlist(g))) + RotatedAxis(), 12, 5)
  saveRDS(obj, file.path(P$out, "seurat_annotated.rds"))
}
