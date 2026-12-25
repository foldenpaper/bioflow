# WGCNA with its own plots. Source: the package's own help pages (?pickSoftThreshold, ?blockwiseModules, ?plotDendroAndColors,
# ?labeledHeatmap, ?verboseScatterplot). The authors' tutorial site did not open when this was written: compare with it when it does.
suppressPackageStartupMessages(library(WGCNA)); options(stringsAsFactors = FALSE)
P <- list(expr = NULL,        # .rds of 01_deseq2.R (vst), or a csv genes x samples on a log scale
          traits = NULL,      # csv: sample, then numeric traits (0/1 for a group)
          out = "results/wgcna", n_genes = 5000, type = "signed", power = NULL, min_module = 30, merge_cut = 0.25, trait = NULL, threads = 2, seed = 12345)
P <- modifyList(P, if (length(a <- commandArgs(TRUE))) jsonlite::fromJSON(a[1]) else list())  # Rscript x.R params.json
if (!l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_ALL", "C.UTF-8"))   # a server in the C locale garbles ·, − and Greek letters in figures
dir.create(file.path(P$out, "figures"), recursive = TRUE, showWarnings = FALSE)
fig <- function(name, draw, w = 7, h = 5) for (dev in c("pdf", "png")) {   # only saves; the drawing is the package's own
  f <- file.path(P$out, "figures", paste0(name, ".", dev))
  if (dev == "pdf") pdf(f, w, h) else png(f, w, h, units = "in", res = 200)
  x <- draw(); if (inherits(x, c("ggplot", "patchwork", "Heatmap", "HeatmapList"))) print(x); dev.off()
}
X <- if (grepl("rds$", P$expr)) SummarizedExperiment::assay(readRDS(P$expr)$vsd) else as.matrix(read.csv(P$expr, row.names = 1, check.names = FALSE))
if (ncol(X) < 15) stop("WGCNA needs at least 15 samples; ", ncol(X), " here")
X <- X[order(matrixStats::rowMads(X), decreasing = TRUE)[seq_len(min(P$n_genes, nrow(X)))], ]
datExpr <- as.data.frame(t(X)); gsg <- goodSamplesGenes(datExpr, verbose = 0); datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
datTraits <- read.csv(P$traits, row.names = 1)[rownames(datExpr), , drop = FALSE]
fig("01_sample_tree_traits", \() plotDendroAndColors(hclust(dist(datExpr), method = "average"), numbers2colors(datTraits, signed = FALSE),
      groupLabels = names(datTraits), main = "Sample dendrogram and trait heatmap"), 11, 6)
enableWGCNAThreads(P$threads)
powers <- c(1:10, seq(12, 20, 2)); sft <- pickSoftThreshold(datExpr, powerVector = powers, networkType = P$type, verbose = 0)
f <- sft$fitIndices
fig("02_soft_threshold", \() { par(mfrow = c(1, 2)); plot(f[, 1], -sign(f[, 3]) * f[, 2], type = "n", xlab = "Soft threshold (power)", ylab = "Scale-free topology fit, signed R^2")
      text(f[, 1], -sign(f[, 3]) * f[, 2], labels = powers, col = "red"); abline(h = 0.85, col = "red")     # base plot: WGCNA has no function for this one
      plot(f[, 1], f[, 5], type = "n", xlab = "Soft threshold (power)", ylab = "Mean connectivity"); text(f[, 1], f[, 5], labels = powers, col = "red") }, 10, 5)
power <- if (is.null(P$power)) sft$powerEstimate else P$power
if (is.na(power)) stop("no power reaches the scale-free fit: look at 02_soft_threshold, check batch and outliers, then set power")
cor <- WGCNA::cor        # stats::cor breaks blockwiseModules
net <- blockwiseModules(datExpr, power = power, networkType = P$type, TOMType = P$type, minModuleSize = P$min_module, mergeCutHeight = P$merge_cut,
                        numericLabels = TRUE, pamRespectsDendro = FALSE, maxBlockSize = ncol(datExpr) + 1, randomSeed = P$seed, verbose = 0)
cor <- stats::cor
colors <- labels2colors(net$colors); print(table(colors))
fig("03_module_dendrogram", \() plotDendroAndColors(net$dendrograms[[1]], colors[net$blockGenes[[1]]], "Module colors", dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05), 11, 6)
MEs <- orderMEs(moduleEigengenes(datExpr, colors)$eigengenes)
mtc <- cor(MEs, datTraits, use = "p"); mtp <- corPvalueStudent(mtc, nrow(datExpr))
txt <- matrix(paste0(signif(mtc, 2), "\n(", signif(mtp, 1), ")"), nrow(mtc))
fig("04_module_trait", \() { par(mar = c(6, 9, 3, 3)); labeledHeatmap(Matrix = mtc, xLabels = names(datTraits), yLabels = names(MEs), ySymbols = names(MEs), colorLabels = FALSE,
      colors = blueWhiteRed(50), textMatrix = txt, setStdMargins = FALSE, cex.text = 0.7, zlim = c(-1, 1), main = "Module-trait relationships") }, 8, 9)
fig("05_eigengene_network", \() plotEigengeneNetworks(MEs, "Eigengene network", marDendro = c(0, 4, 2, 4), marHeatmap = c(5, 6, 2, 2)), 7, 9)
trait <- if (is.null(P$trait)) names(datTraits)[1] else P$trait
MM <- cor(datExpr, MEs, use = "p"); GS <- cor(datExpr, datTraits[[trait]], use = "p")[, 1]
best <- sub("^ME", "", setdiff(names(MEs), "MEgrey")[which.max(abs(mtc[setdiff(names(MEs), "MEgrey"), trait]))]); i <- colors == best
fig("06_MM_vs_GS", \() verboseScatterplot(abs(MM[i, paste0("ME", best)]), abs(GS[i]), xlab = paste("Module membership in", best), ylab = paste("Gene significance for", trait), col = best, abline = TRUE), 6, 6)
write.csv(data.frame(gene = names(datExpr), module = colors, GS = GS, MM = MM[cbind(seq_along(colors), match(paste0("ME", colors), names(MEs)))]), file.path(P$out, "modules.csv"), row.names = FALSE)
write.csv(data.frame(module = rownames(mtc), cor = mtc, p = mtp), file.path(P$out, "module_trait.csv"), row.names = FALSE)
