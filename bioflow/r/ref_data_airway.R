# Reference data for bioflow verify-official: airway (Himes et al. 2014), the data package of the DESeq2 and
# RNA-seq workflow vignettes. Returns its counts and sample sheet unchanged (dex: trt vs untrt, cell = donor).
main <- function(inp, params) {
  suppressPackageStartupMessages({ library(SummarizedExperiment) })
  e <- new.env()
  data("airway", package = "airway", envir = e)
  se <- e$airway
  cd <- as.data.frame(colData(se))[, c("cell", "dex")]
  list(tables = list(counts = as.data.frame(assay(se)), samples = cd), packages = "airway")
}
