# Score published gene signatures per cell with UCell. Official source: vignette("UCell_Seurat", package = "UCell")
suppressPackageStartupMessages({ library(Seurat); library(UCell); library(ggplot2) })
P <- list(input = "results/seurat/seurat_annotated.rds", out = "results/signature", group = "cell_type",
          signatures = list(), smooth = FALSE)     # {"Tcell": ["CD3D","CD3E"], ...}: a complete published set, with its source
P <- modifyList(P, if (length(a <- commandArgs(TRUE))) jsonlite::fromJSON(a[1]) else list())  # Rscript x.R params.json
if (!l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_ALL", "C.UTF-8"))   # a server in the C locale garbles ·, − and Greek letters in figures
dir.create(file.path(P$out, "figures"), recursive = TRUE, showWarnings = FALSE)
fig <- function(name, draw, w = 7, h = 5) for (dev in c("pdf", "png")) {   # only saves; the drawing is the package's own
  f <- file.path(P$out, "figures", paste0(name, ".", dev))
  if (dev == "pdf") pdf(f, w, h) else png(f, w, h, units = "in", res = 200)
  x <- draw(); if (inherits(x, c("ggplot", "patchwork", "Heatmap", "HeatmapList"))) print(x); dev.off()
}
obj <- readRDS(P$input); sig <- lapply(P$signatures, as.character)
for (s in names(sig)) message(s, ": ", sum(sub("[+-]$", "", sig[[s]]) %in% rownames(obj)), " of ", length(sig[[s]]), " genes measured")
obj <- AddModuleScore_UCell(obj, features = sig, name = NULL)
if (isTRUE(P$smooth)) obj <- SmoothKNN(obj, signature.names = names(sig), reduction = "pca")
fig("ucell_umap", \() FeaturePlot(obj, reduction = "umap", features = names(sig)) & theme(aspect.ratio = 1), 10, 9)
fig("ucell_violin", \() VlnPlot(obj, features = names(sig), group.by = P$group, pt.size = 0) & NoLegend(), 12, 9)
write.csv(obj[[]][, c(P$group, names(sig))], file.path(P$out, "ucell_scores.csv"))
