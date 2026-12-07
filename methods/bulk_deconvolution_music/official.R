# Bulk cell-type proportions with MuSiC (Wang, Park, Susztak, Zhang & Li, Nat Commun 2019): weighted NNLS that
# weights genes by their cross-subject consistency in a multi-subject single-cell reference.
main <- function(inp, params) {
  suppressPackageStartupMessages({ library(MuSiC); library(SingleCellExperiment) })
  bulk <- round(as.matrix(inp$bulk))                                   # genes x bulk samples
  sc <- as(inp$sc, "CsparseMatrix")                                    # genes x cells, raw counts
  meta <- inp$cells
  sce <- SingleCellExperiment(assays = list(counts = sc),
                              colData = data.frame(cellType = as.character(meta$cell_type),
                                                   sampleID = as.character(meta$sample),
                                                   row.names = colnames(sc)))
  ct <- if (length(params$cell_types)) as.character(params$cell_types) else NULL
  est <- music_prop(bulk.mtx = bulk, sc.sce = sce, clusters = "cellType", samples = "sampleID",
                    select.ct = ct, verbose = FALSE)
  list(tables = list(weighted = as.data.frame(est$Est.prop.weighted),
                     allgene = as.data.frame(est$Est.prop.allgene)),
       values = list(n_genes = length(intersect(rownames(bulk), rownames(sc)))),
       packages = c("MuSiC", "SingleCellExperiment"))
}
