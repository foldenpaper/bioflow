# Cross-check of DESeq2 with edgeR quasi-likelihood and limma-voom.
# Sources: edgeRUsersGuide() section 1.4 and the case studies of chapter 4; limmaUsersGuide() chapter 15 (15.3 to 15.6)
suppressPackageStartupMessages({ library(edgeR); library(limma) })
P <- list(counts = "counts.csv", samples = "samples.csv", out = "results/edger_limma", condition = "condition",
          treated = NULL, reference = NULL, covariates = character(0), min_fc = NULL, alpha = 0.05)   # min_fc: glmTreat / treat, e.g. 1.2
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
cts <- as.matrix(rd(P$counts)); cd <- rd(P$samples); stopifnot(setequal(colnames(cts), rownames(cd)))
cd <- cd[cd[[P$condition]] %in% c(P$treated, P$reference), , drop = FALSE]; cts <- cts[, rownames(cd)]
cd$group <- factor(cd[[P$condition]], levels = c(P$reference, P$treated))
for (v in P$covariates) if (is.character(cd[[v]])) cd[[v]] <- factor(cd[[v]])
design <- model.matrix(reformulate(c(P$covariates, "group")), cd); co <- ncol(design)

y <- DGEList(counts = cts, group = cd$group)
y <- y[filterByExpr(y, design), , keep.lib.sizes = FALSE]
y <- normLibSizes(y)
fig("01_mds", \() plotMDS(y, col = as.integer(cd$group)), 6, 6)
y <- estimateDisp(y, design)                     # only for the BCV plot; edgeR 4's glmQLFit no longer needs it
fig("02_bcv", \() plotBCV(y), 6, 5)
fit <- glmQLFit(y, design)
fig("03_ql_dispersion", \() plotQLDisp(fit), 6, 5)
qlf <- if (is.null(P$min_fc)) glmQLFTest(fit, coef = co) else glmTreat(fit, coef = co, lfc = log2(P$min_fc))
fig("04_md_edger", \() { plotMD(qlf); abline(h = c(-1, 1), col = "blue") }, 7, 5)
e <- topTags(qlf, n = Inf)$table; write.csv(e, file.path(P$out, "edger_qlf.csv"))

fig("05_voom", \() v <<- voom(y, design, plot = TRUE), 6, 5)
vfit <- lmFit(v, design)
vfit <- if (is.null(P$min_fc)) eBayes(vfit) else treat(vfit, lfc = log2(P$min_fc))
if (is.null(P$min_fc)) { fig("06_plotSA", \() plotSA(vfit), 6, 5); fig("07_volcano_limma", \() volcanoplot(vfit, coef = co, highlight = 10, names = rownames(vfit)), 7, 6) }
l <- if (is.null(P$min_fc)) topTable(vfit, coef = co, n = Inf) else topTreat(vfit, coef = co, n = Inf)
write.csv(l, file.path(P$out, "limma_voom.csv"))
sig <- cbind(edgeR = e[rownames(y), "FDR"] < P$alpha, limma = l[rownames(y), "adj.P.Val"] < P$alpha)
fig("08_venn", \() vennDiagram(vennCounts(sig)), 6, 6)     # limma's own Venn
message(sprintf("FDR < %s: edgeR %d, limma-voom %d, both %d", P$alpha, sum(sig[, 1]), sum(sig[, 2]), sum(sig[, 1] & sig[, 2])))
writeLines(capture.output(sessionInfo()), file.path(P$out, "sessionInfo_edger_limma.txt"))
