# Reference for bioflow verify-official: xCell (Aran et al. 2017) as its README / vignette calls it, on the vignette's
# own SDY420 array data read from the same pinned file: xCellAnalysis(expr, rnaseq = FALSE).
main <- function(inp, params) {
  suppressPackageStartupMessages(library(xCell))
  rds <- params$rds   # the file bioflow.refdata.xcell_sdy420 fetched (SHA-256 checked) into the BioFlow cache
  if (is.null(rds)) {
    cache <- Sys.getenv("BIOFLOW_CACHE", file.path(Sys.getenv("HOME"), ".cache", "bioflow"))
    rds <- file.path(cache, "bench_public", "xcell_sdy420.rds")
  }
  s <- readRDS(rds)
  r <- as.matrix(xCellAnalysis(as.matrix(s$expr), rnaseq = FALSE))
  long <- expand.grid(cell_type = rownames(r), sample = colnames(r), stringsAsFactors = FALSE)
  long$score <- r[cbind(long$cell_type, long$sample)]
  rownames(long) <- paste("xcell", long$sample, long$cell_type, sep = "|")
  list(tables = list(res = long), packages = "xCell")
}
