# Two-group bulk RNA-seq with DESeq2, in the order of its vignette. Source: vignette("DESeq2") ; volcano: vignette("EnhancedVolcano")
suppressPackageStartupMessages({ library(DESeq2); library(pheatmap); library(RColorBrewer); library(EnhancedVolcano); library(ggplot2) })
P <- list(counts = "counts.csv",      # genes x samples, raw integer counts, first column = gene
          samples = "samples.csv",    # first column = sample name, then condition and any covariate
          out = "results/deseq2", condition = "condition", treated = NULL, reference = NULL,
          covariates = character(0),  # batch or pairing: ~ covariates + condition
          alpha = 0.05,
          lfc_threshold = 0,          # > 0 tests |LFC| > threshold inside results(); do not filter on fold change afterwards
          volcano_fc = 1, label = NULL)
P <- modifyList(P, if (length(a <- commandArgs(TRUE))) jsonlite::fromJSON(a[1]) else list())  # Rscript x.R params.json
if (!l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_ALL", "C.UTF-8"))   # a server in the C locale garbles ·, − and Greek letters in figures
dir.create(file.path(P$out, "figures"), recursive = TRUE, showWarnings = FALSE)
fig <- function(name, draw, w = 7, h = 5) for (dev in c("pdf", "png")) {   # only saves; the drawing is the package's own
  f <- file.path(P$out, "figures", paste0(name, ".", dev))
  if (dev == "pdf") pdf(f, w, h) else png(f, w, h, units = "in", res = 200)
  x <- draw(); if (inherits(x, c("ggplot", "patchwork", "Heatmap", "HeatmapList"))) print(x); dev.off()
}
stopifnot(!is.null(P$treated), !is.null(P$reference))
rd <- function(f) read.table(f, header = TRUE, row.names = 1, sep = if (grepl("tsv|txt", f)) "\t" else ",", check.names = FALSE)
cts <- as.matrix(rd(P$counts)); coldata <- rd(P$samples)
if (!setequal(colnames(cts), rownames(coldata))) stop("sample names differ: ", toString(union(setdiff(colnames(cts), rownames(coldata)), setdiff(rownames(coldata), colnames(cts)))))
if (any(cts != round(cts))) stop("not raw counts (FPKM / TPM / log values?): DESeq2 needs integers; Salmon or RSEM output goes through tximport")
cts <- cts[, rownames(coldata)]
coldata$condition_ <- factor(as.character(coldata[[P$condition]])); keep <- coldata$condition_ %in% c(P$treated, P$reference)
if (any(!keep)) message("samples of other groups stay in the model, only the contrast is ", P$treated, " vs ", P$reference)
coldata$condition_ <- relevel(coldata$condition_, ref = P$reference)
for (v in P$covariates) if (is.character(coldata[[v]])) coldata[[v]] <- factor(coldata[[v]])
n <- table(coldata$condition_)[c(P$reference, P$treated)]; print(n)
if (min(n) < 2) stop("no test without replicates") ; if (min(n) == 2) warning("2 replicates per group: exploratory")

dds <- DESeqDataSetFromMatrix(cts, coldata, design = reformulate(c(P$covariates, "condition_")))
dds <- dds[rowSums(counts(dds) >= 10) >= min(n), ]
dds <- DESeq(dds)
coef <- paste0("condition__", make.names(P$treated), "_vs_", make.names(P$reference))
res <- results(dds, name = coef, alpha = P$alpha, lfcThreshold = P$lfc_threshold)
resLFC <- lfcShrink(dds, coef = coef, type = "apeglm")        # for ranking and plots; its p value is still the test above
summary(res)
tab <- as.data.frame(res); tab$log2FC_shrunk <- resLFC$log2FoldChange; tab <- tab[order(tab$pvalue), ]
write.csv(tab, file.path(P$out, "deseq2_results.csv"))
write.csv(counts(dds, normalized = TRUE), file.path(P$out, "normalized_counts.csv"))

vsd <- if (nrow(dds) >= 1000) vst(dds, blind = FALSE) else varianceStabilizingTransformation(dds, blind = FALSE)
grp <- c("condition_", P$covariates)
fig("01_pca", \() plotPCA(vsd, intgroup = grp), 7, 5)
sampleDists <- dist(t(assay(vsd))); m <- as.matrix(sampleDists); colnames(m) <- NULL
fig("02_sample_distance", \() pheatmap(m, clustering_distance_rows = sampleDists, clustering_distance_cols = sampleDists,
      col = colorRampPalette(rev(brewer.pal(9, "Blues")))(255)), 7, 6)
fig("03_dispersion", \() plotDispEsts(dds), 6, 5)
fig("04_cooks", \() { par(mar = c(8, 5, 2, 2)); boxplot(log10(assays(dds)[["cooks"]]), range = 0, las = 2) }, 7, 5)
fig("05_ma", \() { par(mfrow = c(1, 2)); DESeq2::plotMA(res, main = "MLE"); DESeq2::plotMA(resLFC, main = "apeglm") }, 11, 5)
fig("06_volcano", \() EnhancedVolcano(tab, lab = rownames(tab), selectLab = P$label, x = "log2FoldChange", y = "padj", pCutoff = P$alpha,
      FCcutoff = P$volcano_fc, title = paste(P$treated, "vs", P$reference), subtitle = NULL, ylab = bquote(~-Log[10] ~ "adjusted P")), 8, 9)
top <- rownames(tab)[seq_len(min(30, sum(tab$padj < P$alpha, na.rm = TRUE)))]
if (length(top) > 1) fig("07_top_genes_heatmap", \() pheatmap(assay(vsd)[top, ], scale = "row", annotation_col = as.data.frame(colData(dds)[, grp, drop = FALSE])), 7, 8)
g <- head(unique(c(P$label, rownames(tab))), 4)
fig("08_plot_counts", \() { par(mfrow = c(2, 2)); for (x in g) plotCounts(dds, gene = x, intgroup = "condition_") }, 8, 8)
saveRDS(list(dds = dds, res = res, resLFC = resLFC, vsd = vsd), file.path(P$out, "deseq2.rds"))
writeLines(capture.output(sessionInfo()), file.path(P$out, "sessionInfo_deseq2.txt"))
