# Condition effect inside one cell type, with the biological sample as the unit.
# Seurat's own route: https://satijalab.org/seurat/articles/de_vignette  (AggregateExpression -> FindMarkers(test.use = "DESeq2"))
# A design with a covariate (batch, donor pairing) goes to DESeq2 itself on the same pseudobulk counts: vignette("DESeq2").
suppressPackageStartupMessages({ library(Seurat); library(DESeq2); library(EnhancedVolcano); library(ggplot2) })
P <- list(input = "results/seurat/seurat_annotated.rds", out = "results/de", sample = "sample", condition = "condition",
          cell_type = "cell_type", which = NULL,         # which: the cell type to test
          treated = NULL, reference = NULL,              # both required
          covariates = character(0),                     # e.g. "donor" for paired samples, "batch"
          min_cells = 10, alpha = 0.05, lfc_line = 1)
P <- modifyList(P, if (length(a <- commandArgs(TRUE))) jsonlite::fromJSON(a[1]) else list())  # Rscript x.R params.json
if (!l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_ALL", "C.UTF-8"))   # a server in the C locale garbles ·, − and Greek letters in figures
dir.create(file.path(P$out, "figures"), recursive = TRUE, showWarnings = FALSE)
fig <- function(name, draw, w = 7, h = 5) for (dev in c("pdf", "png")) {   # only saves; the drawing is the package's own
  f <- file.path(P$out, "figures", paste0(name, ".", dev))
  if (dev == "pdf") pdf(f, w, h) else png(f, w, h, units = "in", res = 200)
  x <- draw(); if (inherits(x, c("ggplot", "patchwork", "Heatmap", "HeatmapList"))) print(x); dev.off()
}
stopifnot(!is.null(P$which), !is.null(P$treated), !is.null(P$reference))
obj <- readRDS(P$input)
md <- obj[[]]
use <- md[[P$cell_type]] == P$which & md[[P$condition]] %in% c(P$treated, P$reference)
obj <- obj[, use]
obj$pb_id <- gsub("_", "-", paste(obj[[]][[P$sample]], obj[[]][[P$condition]], sep = "--"))  # Seurat turns _ into - in names
n <- table(obj$pb_id); obj <- obj[, obj$pb_id %in% names(n)[n >= P$min_cells]]
cts <- AggregateExpression(obj, assays = "RNA", group.by = "pb_id", return.seurat = FALSE)$RNA
colnames(cts) <- sub("^g(?=[0-9])", "", colnames(cts), perl = TRUE)
cd <- unique(obj[[]][, unique(c("pb_id", P$sample, P$condition, P$covariates))])
stopifnot(!anyDuplicated(cd$pb_id)); rownames(cd) <- cd$pb_id; cd <- cd[colnames(cts), ]
cd$condition_ <- factor(as.character(cd[[P$condition]]), levels = c(P$reference, P$treated))
reps <- table(cd$condition_); print(reps)
if (min(reps) < 2) stop("a test needs at least 2 samples per group (3 to conclude); with 1 only describe")
if (min(reps) == 2) warning("2 samples per group: exploratory")
for (v in P$covariates) if (is.character(cd[[v]])) cd[[v]] <- factor(cd[[v]])

dds <- DESeqDataSetFromMatrix(round(as.matrix(cts)), cd, design = reformulate(c(P$covariates, "condition_")))
dds <- dds[rowSums(counts(dds) >= 10) >= min(reps), ]     # the vignette's pre-filter
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition_", P$treated, P$reference), alpha = P$alpha)
summary(res)
tab <- as.data.frame(res[order(res$pvalue), ]); tag <- make.names(P$which)
write.csv(tab, file.path(P$out, paste0("de_", tag, ".csv")))
vsd <- if (nrow(dds) >= 1000) vst(dds, blind = FALSE) else varianceStabilizingTransformation(dds, blind = FALSE)
fig(paste0(tag, "_pca"), \() plotPCA(vsd, intgroup = "condition_"), 6, 5)
fig(paste0(tag, "_dispersion"), \() plotDispEsts(dds), 6, 5)
fig(paste0(tag, "_ma"), \() DESeq2::plotMA(res), 6, 5)
fig(paste0(tag, "_volcano"), \() EnhancedVolcano(tab, lab = rownames(tab), x = "log2FoldChange", y = "padj", pCutoff = P$alpha,
      FCcutoff = P$lfc_line, title = P$which, subtitle = paste(P$treated, "vs", P$reference), ylab = bquote(~-Log[10] ~ "adjusted P")), 8, 9)
top <- head(rownames(tab), 4)
# one dot per sample, never a cell-level p value
fig(paste0(tag, "_top_counts"), \() { par(mfrow = c(2, 2)); for (g in top) plotCounts(dds, gene = g, intgroup = "condition_") }, 8, 8)
fig(paste0(tag, "_top_violin"), \() VlnPlot(obj, features = head(top, 2), group.by = "pb_id", ncol = 1) & NoLegend(), 9, 9)
writeLines(capture.output(sessionInfo()), file.path(P$out, "sessionInfo_03.txt"))
