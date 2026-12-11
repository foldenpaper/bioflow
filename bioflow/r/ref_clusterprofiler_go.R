# Reference for bioflow verify-official: the clusterProfiler book's GO over-representation example,
# gene <- names(geneList)[abs(geneList) > 2]; enrichGO(gene, universe = names(geneList), OrgDb = org.Hs.eg.db,
# ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.01, qvalueCutoff = 0.05, readable = TRUE); simplify(ego).
# The book works on Entrez ids (DOSE::geneList), the card on symbols: the terms and P values must agree.
main <- function(inp, params) {
  suppressPackageStartupMessages({library(clusterProfiler); library(org.Hs.eg.db)})
  de <- inp$de
  geneList <- setNames(de$log2FoldChange, de$entrez)
  gene <- names(geneList)[abs(geneList) > params$lfc]
  ego <- enrichGO(gene = gene, universe = names(geneList), OrgDb = org.Hs.eg.db, ont = "BP",
                  pAdjustMethod = "BH", pvalueCutoff = 0.01, qvalueCutoff = 0.05, readable = TRUE)
  ego <- simplify(ego)
  res <- as.data.frame(ego)
  rownames(res) <- res$ID
  list(tables = list(res = res), packages = c("clusterProfiler", "org.Hs.eg.db"))
}
