# Reference for bioflow verify-official: the clusterProfiler book's MSigDB over-representation call,
# enricher(gene, TERM2GENE = m_t2g), here with the MSigDB hallmark sets (gs_name, gene_symbol) and, as the card
# always does, the tested genes as background: universe = all genes of geneList. Hits: geneList > 2 (up).
main <- function(inp, params) {
  suppressPackageStartupMessages(library(clusterProfiler))
  de <- inp$de
  gene <- as.character(de$gene[de$log2FoldChange > params$lfc])
  m_t2g <- data.frame(gs_name = as.character(inp$sets$set), gene_symbol = as.character(inp$sets$gene))
  em <- enricher(gene, TERM2GENE = m_t2g, universe = as.character(de$gene))
  res <- as.data.frame(em)
  rownames(res) <- res$ID
  list(tables = list(res = res), packages = "clusterProfiler")
}
