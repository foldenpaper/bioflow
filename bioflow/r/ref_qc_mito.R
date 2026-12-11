# Reference for bioflow verify-official: percent of counts on mitochondrial genes the OSCA way
# (Orchestrating Single-Cell Analysis, "Quality control"): genes on seqnames "MT" from the annotation, then
# scuttle::perCellQCMetrics(counts, subsets = list(Mito = is.mito)).
main <- function(inp, params) {
  suppressPackageStartupMessages(library(scuttle))
  cts <- as.matrix(inp$counts)
  is.mito <- rownames(cts) %in% inp$genes$gene[toupper(inp$genes$chromosome) %in% c("MT", "M", "CHRM")]
  qc <- perCellQCMetrics(cts, subsets = list(Mito = is.mito))
  list(tables = list(mito = data.frame(mito_percent = qc$subsets_Mito_percent, row.names = colnames(cts))),
       packages = "scuttle")
}
