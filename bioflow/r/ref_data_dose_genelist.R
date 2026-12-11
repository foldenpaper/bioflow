# Reference data for bioflow verify-official: DOSE::geneList, the example of the clusterProfiler book (Yu 2012;
# Wu et al. 2021): 12495 genes (Entrez) with log2 fold changes from breast cancer GSE11121, mapped to symbols
# with clusterProfiler::bitr(fromType = "ENTREZID", toType = "SYMBOL", OrgDb = org.Hs.eg.db) as the book does.
main <- function(inp, params) {
  suppressPackageStartupMessages({library(clusterProfiler); library(org.Hs.eg.db)})
  e <- new.env()
  data(geneList, package = "DOSE", envir = e)
  gl <- e$geneList
  map <- suppressMessages(suppressWarnings(bitr(names(gl), fromType = "ENTREZID", toType = "SYMBOL",
                                                OrgDb = org.Hs.eg.db)))
  map <- map[!duplicated(map$ENTREZID) & !duplicated(map$SYMBOL), ]
  list(tables = list(de = data.frame(gene = map$SYMBOL, entrez = map$ENTREZID,
                                     log2FoldChange = as.numeric(gl[map$ENTREZID]))),
       packages = c("DOSE", "clusterProfiler", "org.Hs.eg.db"))
}
