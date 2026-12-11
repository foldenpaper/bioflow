# Reference for bioflow verify-official: the estimate package vignette ("estimate" help example) run unchanged on its
# own example file: filterCommonGenes(id = "GeneSymbol"), then estimateScore(platform = "affymetrix").
main <- function(inp, params) {
  library(estimate)
  in.f <- system.file("extdata", "sample_input.txt", package = "estimate")
  gct <- tempfile(fileext = ".gct"); out <- tempfile(fileext = ".gct")
  filterCommonGenes(input.f = in.f, output.f = gct, id = "GeneSymbol")
  estimateScore(input.ds = gct, output.ds = out, platform = "affymetrix")
  e <- read.delim(out, skip = 2, check.names = FALSE)
  M <- as.matrix(e[, -(1:2)]); rownames(M) <- e$NAME
  long <- expand.grid(cell_type = rownames(M), sample = colnames(M), stringsAsFactors = FALSE)
  long$score <- M[cbind(long$cell_type, long$sample)]
  rownames(long) <- paste("estimate", long$sample, long$cell_type, sep = "|")
  list(tables = list(res = long), packages = "estimate")
}
