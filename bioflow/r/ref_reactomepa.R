# Reference for bioflow verify-official: the ReactomePA vignette's over-representation example,
# de <- names(geneList)[abs(geneList) > 1.5]; enrichPathway(gene = de, pvalueCutoff = 0.05, readable = TRUE),
# with universe = names(geneList) added because the card always tests against the measured genes.
main <- function(inp, params) {
  suppressPackageStartupMessages(library(ReactomePA))
  de0 <- inp$de
  geneList <- setNames(de0$log2FoldChange, de0$entrez)
  de <- names(geneList)[abs(geneList) > params$lfc]
  x <- enrichPathway(gene = de, pvalueCutoff = 0.05, readable = TRUE, universe = names(geneList))
  res <- as.data.frame(x)
  rownames(res) <- res$ID
  list(tables = list(res = res), packages = "ReactomePA")
}
