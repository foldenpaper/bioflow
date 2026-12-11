# Reference for bioflow verify-official: MuSiC (Wang et al. 2019) as its tutorial calls it
# (xuranw.github.io/MuSiC/articles/MuSiC.html, "Estimation of cell type proportions"), on the tutorial's own files
# read from the pinned copies bioflow.refdata.music_gse50244 fetched (SHA-256 checked).
main <- function(inp, params) {
  suppressPackageStartupMessages({ library(MuSiC); library(Biobase); library(SingleCellExperiment) })
  GSE50244.bulk.eset <- readRDS(inp$files$bulk)
  EMTAB.sce <- readRDS(inp$files$sc)
  bulk.mtx <- exprs(GSE50244.bulk.eset)
  Est.prop.GSE50244 <- music_prop(bulk.mtx = bulk.mtx, sc.sce = EMTAB.sce, clusters = "cellType",
                                  samples = "sampleID", select.ct = c("alpha", "beta", "delta", "gamma",
                                                                      "acinar", "ductal"), verbose = FALSE)
  w <- Est.prop.GSE50244$Est.prop.weighted
  long <- expand.grid(sample = rownames(w), cell_type = colnames(w), stringsAsFactors = FALSE)
  long$fraction <- w[cbind(long$sample, long$cell_type)]
  rownames(long) <- paste(long$sample, long$cell_type, sep = "|")
  list(tables = list(res = long), packages = "MuSiC")
}
