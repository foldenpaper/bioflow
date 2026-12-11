# Reference for bioflow verify-official: the ?camera help-page calls (limma), on the same matrix and sets:
# camera(y, list(set1 = index1, set2 = index2), design, inter.gene.cor = NA) and fry(y, index, design).
main <- function(inp, params) {
  suppressPackageStartupMessages(library(limma))
  y <- t(as.matrix(inp$values))
  design <- cbind(Intercept = 1, Group = as.numeric(inp$samples$condition == "B"))
  idx <- ids2indices(split(as.character(inp$sets$gene), inp$sets$set), rownames(y))
  igc <- if (is.null(params$inter_gene_cor)) NA else params$inter_gene_cor
  res <- camera(y, idx, design, inter.gene.cor = igc)
  fr <- fry(y, idx, design)
  list(tables = list(res = res, fry = fr), packages = "limma")
}
