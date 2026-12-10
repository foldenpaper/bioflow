# Reference data for bioflow verify-official: parathyroidSE (Haglund et al. 2012, J Clin Endocrinol Metab), the
# data set of the earlier DESeq2 / DEXSeq vignettes: parathyroid tumours from 4 patients, Control / DPN / OHT.
# Technical runs are merged with DESeq2::collapseReplicates (as the vignette), 48 h samples kept (one per patient
# and treatment: a three-group design paired by patient).
main <- function(inp, params) {
  suppressPackageStartupMessages({ library(SummarizedExperiment); library(DESeq2) })
  e <- new.env()
  data("parathyroidGenesSE", package = "parathyroidSE", envir = e)
  se <- e$parathyroidGenesSE
  dds <- DESeqDataSet(se, design = ~ 1)
  dds <- collapseReplicates(dds, groupby = dds$experiment, run = dds$run)
  dds <- dds[, dds$time == "48h"]
  cd <- as.data.frame(colData(dds))[, c("patient", "treatment")]
  cd$patient <- paste0("P", cd$patient)
  list(tables = list(counts = as.data.frame(counts(dds)), samples = cd), packages = "parathyroidSE")
}
