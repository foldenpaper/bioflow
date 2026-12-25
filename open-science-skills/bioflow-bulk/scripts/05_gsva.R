# Pathway score per sample, then a limma test on the scores. Source: vignette("GSVA", package = "GSVA")
suppressPackageStartupMessages({ library(GSVA); library(limma); library(pheatmap) })
P <- list(expr = NULL,       # .rds of 01_deseq2.R (its vst values), or a csv of log-scale values
          samples = NULL, gmt = NULL, species = "Homo sapiens", collection = "H", subcollection = NULL, out = "results/gsva",
          method = "gsva",   # or "ssgsea"
          condition = "condition", treated = NULL, reference = NULL, covariates = character(0), min_size = 5, max_size = 500, alpha = 0.05)
P <- modifyList(P, if (length(a <- commandArgs(TRUE))) jsonlite::fromJSON(a[1]) else list())  # Rscript x.R params.json
if (!l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_ALL", "C.UTF-8"))   # a server in the C locale garbles ·, − and Greek letters in figures
dir.create(file.path(P$out, "figures"), recursive = TRUE, showWarnings = FALSE)
fig <- function(name, draw, w = 7, h = 5) for (dev in c("pdf", "png")) {   # only saves; the drawing is the package's own
  f <- file.path(P$out, "figures", paste0(name, ".", dev))
  if (dev == "pdf") pdf(f, w, h) else png(f, w, h, units = "in", res = 200)
  x <- draw(); if (inherits(x, c("ggplot", "patchwork", "Heatmap", "HeatmapList"))) print(x); dev.off()
}
if (grepl("rds$", P$expr)) { d <- readRDS(P$expr); X <- SummarizedExperiment::assay(d$vsd); cd <- as.data.frame(SummarizedExperiment::colData(d$vsd)) } else {
  X <- as.matrix(read.csv(P$expr, row.names = 1, check.names = FALSE)); cd <- read.csv(P$samples, row.names = 1)[colnames(X), , drop = FALSE] }
sets <- if (!is.null(P$gmt)) fgsea::gmtPathways(P$gmt) else { m <- msigdbr::msigdbr(species = P$species, collection = P$collection, subcollection = P$subcollection); split(m$gene_symbol, m$gs_name) }
par_ <- if (P$method == "gsva") gsvaParam(X, sets, minSize = P$min_size, maxSize = P$max_size) else ssgseaParam(X, sets, minSize = P$min_size, maxSize = P$max_size)
es <- gsva(par_, verbose = FALSE); write.csv(es, file.path(P$out, "scores.csv"))
if (!is.null(P$treated)) {
  cd <- cd[cd[[P$condition]] %in% c(P$treated, P$reference), , drop = FALSE]; cd$group <- factor(cd[[P$condition]], levels = c(P$reference, P$treated))
  mod <- model.matrix(reformulate(c(P$covariates, "group")), cd)
  gssizes <- geneSetSizes(es)
  fit <- eBayes(lmFit(es[, rownames(cd)], mod), robust = TRUE, trend = sqrt(gssizes))   # the vignette's gene-set-size trend
  tt <- topTable(fit, coef = ncol(mod), n = Inf); write.csv(tt, file.path(P$out, "limma_on_scores.csv"))
  message(sum(tt$adj.P.Val < P$alpha), " of ", nrow(tt), " sets at FDR ", P$alpha)
  top <- rownames(tt)[seq_len(min(30, nrow(tt)))]
  # GSVA has no plotting function; the vignette draws a base heatmap, pheatmap is the same with a legend
  fig("score_heatmap", \() pheatmap(es[top, rownames(cd)], scale = "row", annotation_col = cd[, "group", drop = FALSE]), 10, 9)
}
