# Does the share of a cell type change between conditions? propeller (speckle), samples as replicates.
# Official source: vignette("speckle", package = "speckle"); Phipson et al., Bioinformatics 2022
suppressPackageStartupMessages({ library(speckle); library(limma); library(Seurat); library(ggplot2) })
P <- list(input = "results/seurat/seurat_annotated.rds", out = "results/composition", sample = "sample",
          condition = "condition", cell_type = "cell_type", transform = "logit",
          pair = NULL)           # metadata column to block on (donor of paired samples)
P <- modifyList(P, if (length(a <- commandArgs(TRUE))) jsonlite::fromJSON(a[1]) else list())  # Rscript x.R params.json
if (!l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_ALL", "C.UTF-8"))   # a server in the C locale garbles ·, − and Greek letters in figures
dir.create(file.path(P$out, "figures"), recursive = TRUE, showWarnings = FALSE)
fig <- function(name, draw, w = 7, h = 5) for (dev in c("pdf", "png")) {   # only saves; the drawing is the package's own
  f <- file.path(P$out, "figures", paste0(name, ".", dev))
  if (dev == "pdf") pdf(f, w, h) else png(f, w, h, units = "in", res = 200)
  x <- draw(); if (inherits(x, c("ggplot", "patchwork", "Heatmap", "HeatmapList"))) print(x); dev.off()
}
obj <- readRDS(P$input); md <- droplevels(obj[[]])
clusters <- factor(md[[P$cell_type]]); sample <- factor(md[[P$sample]]); group <- factor(md[[P$condition]])
si <- unique(data.frame(sample, group, pair = if (is.null(P$pair)) NA else md[[P$pair]])); print(table(si$group))
if (anyDuplicated(si$sample)) stop("a sample appears in two conditions: use one id per sample x condition")
if (min(table(si$group)) < 2) stop("propeller needs at least 2 samples per condition")
if (is.null(P$pair)) {
  tab <- propeller(clusters = clusters, sample = sample, group = group, transform = P$transform)
} else {                          # the vignette's design for an extra factor
  props <- getTransformedProps(clusters, sample, transform = P$transform)
  si <- si[match(colnames(props$Proportions), si$sample), ]
  grp <- droplevels(si$group); pair <- factor(si$pair)
  design <- model.matrix(~ 0 + grp + pair); colnames(design)[1:2] <- c("a", "b")
  stopifnot(nlevels(grp) == 2)
  tab <- propeller.ttest(props, design, contrasts = makeContrasts(b - a, levels = design), robust = TRUE, trend = FALSE, sort = TRUE)
  message("contrast: ", levels(grp)[2], " - ", levels(grp)[1])
}
print(tab); write.csv(tab, file.path(P$out, "propeller.csv"))
fig("cell_type_props", \() plotCellTypeProps(clusters = clusters, sample = sample) + RotatedAxis(), 10, 6)
props <- getTransformedProps(clusters, sample, transform = P$transform)
fig("cell_type_mean_var", \() plotCellTypeMeanVar(props$Counts), 6, 5)
# per-sample dots: speckle has no function for this; it is the stripchart of its vignette
g <- si$group[match(colnames(props$Proportions), si$sample)]; k <- nrow(props$Proportions); nc <- ceiling(sqrt(k))
fig("cell_type_stripchart", \() { par(mfrow = c(ceiling(k / nc), nc))
  for (i in seq_len(k)) { stripchart(as.numeric(props$Proportions[i, ]) ~ g, vertical = TRUE, pch = 16, method = "jitter", cex = 1.5,
    col = ggplotColors(nlevels(g)), ylab = "Proportions"); title(rownames(props$Proportions)[i]) } }, 11, 10)
