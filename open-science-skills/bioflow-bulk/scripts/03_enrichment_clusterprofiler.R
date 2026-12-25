# GO / KEGG / MSigDB over-representation and GSEA with clusterProfiler, drawn by enrichplot.
# Source: https://yulab-smu.top/biomedical-knowledge-mining-book/ (go-enrichment, kegg-enrichment, universal-enrichment, enrichplot chapters)
suppressPackageStartupMessages({ library(clusterProfiler); library(enrichplot); library(ggplot2) })
P <- list(de = "results/deseq2/deseq2_results.csv", out = "results/enrichment", organism = "human", keytype = "SYMBOL",
          stat = "stat", padj = "padj", lfc = "log2FoldChange", alpha = 0.05, lfc_cut = 0,
          ont = "BP", kegg = TRUE,            # KEGG needs the network; gson_KEGG() saves a copy for an offline server
          msigdb = "H", msigdb_sub = NULL,    # msigdbr collection, or NULL to skip
          show = 15, seed = 1)
P <- modifyList(P, if (length(a <- commandArgs(TRUE))) jsonlite::fromJSON(a[1]) else list())  # Rscript x.R params.json
if (!l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_ALL", "C.UTF-8"))   # a server in the C locale garbles ·, − and Greek letters in figures
dir.create(file.path(P$out, "figures"), recursive = TRUE, showWarnings = FALSE)
fig <- function(name, draw, w = 7, h = 5) for (dev in c("pdf", "png")) {   # only saves; the drawing is the package's own
  f <- file.path(P$out, "figures", paste0(name, ".", dev))
  if (dev == "pdf") pdf(f, w, h) else png(f, w, h, units = "in", res = 200)
  x <- draw(); if (inherits(x, c("ggplot", "patchwork", "Heatmap", "HeatmapList"))) print(x); dev.off()
}
db <- c(human = "org.Hs.eg.db", mouse = "org.Mm.eg.db")[[P$organism]]; suppressPackageStartupMessages(library(db, character.only = TRUE))
de <- read.csv(P$de, row.names = 1); de <- de[!is.na(de[[P$stat]]) & !is.na(de[[P$padj]]), ]   # tested genes = the universe
id <- bitr(rownames(de), fromType = P$keytype, toType = unique(setdiff(c("ENTREZID", "SYMBOL"), P$keytype)), OrgDb = db)
id <- id[!duplicated(id[[P$keytype]]) & !duplicated(id$ENTREZID), ]; de <- de[id[[P$keytype]], ]; ez <- id$ENTREZID
sym <- if (P$keytype == "SYMBOL") rownames(de) else id$SYMBOL
ranked <- function(x) sort(setNames(de[[P$stat]], x), decreasing = TRUE)
lfc <- setNames(de[[P$lfc]], sym)
lists <- list(up = de[[P$padj]] < P$alpha & de[[P$lfc]] > P$lfc_cut, down = de[[P$padj]] < P$alpha & de[[P$lfc]] < -P$lfc_cut)
save_tab <- function(x, n) write.csv(as.data.frame(x), file.path(P$out, paste0(n, ".csv")), row.names = FALSE)
some <- function(x) !is.null(x) && nrow(as.data.frame(x)) > 0
ora_figs <- function(x, n) if (some(x)) {
  fig(paste0(n, "_dotplot"), \() dotplot(x, showCategory = P$show), 8, 8)
  fig(paste0(n, "_barplot"), \() barplot(x, showCategory = P$show), 8, 8)
  fig(paste0(n, "_cnetplot"), \() cnetplot(x, showCategory = 5, foldChange = lfc), 10, 9)
  if (nrow(as.data.frame(x)) > 2) fig(paste0(n, "_emapplot"), \() emapplot(pairwise_termsim(x), showCategory = P$show), 10, 9) }
gsea_figs <- function(x, n) if (some(x)) {
  d <- as.data.frame(x); best <- d$ID[order(-abs(d$NES))][seq_len(min(3, nrow(d)))]
  fig(paste0(n, "_dotplot"), \() dotplot(x, showCategory = P$show, split = ".sign") + facet_grid(. ~ .sign), 10, 8)
  fig(paste0(n, "_ridgeplot"), \() ridgeplot(x, showCategory = P$show), 9, 9)
  fig(paste0(n, "_gseaplot2"), \() gseaplot2(x, geneSetID = best, pvalue_table = TRUE), 9, 7) }

for (d in names(lists)) { if (sum(lists[[d]]) < 10) { message(d, ": fewer than 10 genes, no over-representation test"); next }
  ego <- enrichGO(ez[lists[[d]]], OrgDb = db, universe = ez, ont = P$ont, pAdjustMethod = "BH", readable = TRUE)
  if (some(ego)) ego <- clusterProfiler::simplify(ego)       # drops near-duplicate GO terms
  save_tab(ego, paste0("GO_", d)); ora_figs(ego, paste0("GO_", d))
  if (isTRUE(P$kegg)) { kk <- enrichKEGG(ez[lists[[d]]], organism = c(human = "hsa", mouse = "mmu")[[P$organism]], universe = ez)
    if (some(kk)) kk <- setReadable(kk, db, "ENTREZID"); save_tab(kk, paste0("KEGG_", d)); ora_figs(kk, paste0("KEGG_", d)) } }
set.seed(P$seed)
gse <- gseGO(ranked(ez), OrgDb = db, ont = P$ont, seed = TRUE, verbose = FALSE); save_tab(gse, "GSEA_GO"); gsea_figs(gse, "GSEA_GO")
if (!is.null(P$msigdb)) {
  m <- msigdbr::msigdbr(species = c(human = "Homo sapiens", mouse = "Mus musculus")[[P$organism]], collection = P$msigdb, subcollection = P$msigdb_sub)
  em <- GSEA(ranked(sym), TERM2GENE = m[, c("gs_name", "gene_symbol")], seed = TRUE, verbose = FALSE, pvalueCutoff = 1)
  save_tab(em, "GSEA_MSigDB"); gsea_figs(em, "GSEA_MSigDB"); message("MSigDB version: ", paste(unique(m$db_version), collapse = ", ")) }
writeLines(capture.output(sessionInfo()), file.path(P$out, "sessionInfo_enrichment.txt"))
