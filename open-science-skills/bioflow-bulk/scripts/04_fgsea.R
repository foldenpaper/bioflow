# Pre-ranked GSEA with fgsea and its own two plots. Source: vignette("fgsea-tutorial", package = "fgsea")
suppressPackageStartupMessages({ library(fgsea); library(data.table); library(ggplot2) })
P <- list(de = "results/deseq2/deseq2_results.csv", stat = "stat", out = "results/fgsea",
          gmt = NULL, species = "Homo sapiens", collection = "H", subcollection = NULL,  # a .gmt file, or an msigdbr collection
          show = character(0), min_size = 15, max_size = 500, seed = 42)
P <- modifyList(P, if (length(a <- commandArgs(TRUE))) jsonlite::fromJSON(a[1]) else list())  # Rscript x.R params.json
if (!l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_ALL", "C.UTF-8"))   # a server in the C locale garbles ·, − and Greek letters in figures
dir.create(file.path(P$out, "figures"), recursive = TRUE, showWarnings = FALSE)
fig <- function(name, draw, w = 7, h = 5) for (dev in c("pdf", "png")) {   # only saves; the drawing is the package's own
  f <- file.path(P$out, "figures", paste0(name, ".", dev))
  if (dev == "pdf") pdf(f, w, h) else png(f, w, h, units = "in", res = 200)
  x <- draw(); if (inherits(x, c("ggplot", "patchwork", "Heatmap", "HeatmapList"))) print(x); dev.off()
}
de <- read.csv(P$de, row.names = 1); s <- de[[P$stat]]; names(s) <- rownames(de)
ranks <- sort(s[is.finite(s)], decreasing = TRUE)        # the signed test statistic, not the p value or a bare fold change
pathways <- if (!is.null(P$gmt)) gmtPathways(P$gmt) else { m <- msigdbr::msigdbr(species = P$species, collection = P$collection, subcollection = P$subcollection); split(m$gene_symbol, m$gs_name) }
message(sprintf("%.0f%% of the gene-set genes are in the ranking", 100 * mean(unique(unlist(pathways)) %in% names(ranks))))
set.seed(P$seed)
res <- fgsea(pathways = pathways, stats = ranks, eps = 0.0, minSize = P$min_size, maxSize = P$max_size)
fwrite(res[order(pval)], file.path(P$out, "fgsea.tsv"), sep = "\t", sep2 = c("", " ", ""))
top <- c(res[ES > 0][head(order(pval), n = 10), pathway], rev(res[ES < 0][head(order(pval), n = 10), pathway]))
fig("gsea_table", \() plotGseaTable(pathways[top], ranks, res, gseaParam = 0.5), 11, 7)
col <- collapsePathways(res[order(pval)][padj < 0.05], pathways, ranks)
main <- res[pathway %in% col$mainPathways][order(-NES), pathway]
if (length(main)) fig("gsea_table_collapsed", \() plotGseaTable(pathways[main], ranks, res, gseaParam = 0.5), 11, 7)
for (p in unique(c(intersect(P$show, res$pathway), res[order(pval)][1:3, pathway])))
  fig(paste0("enrichment_", make.names(p)), \() plotEnrichment(pathways[[p]], ranks) + labs(title = p), 7, 4)
writeLines(capture.output(sessionInfo()), file.path(P$out, "sessionInfo_fgsea.txt"))
