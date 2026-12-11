# Reference data for bioflow verify-official: the MuSiC tutorial data (xuranw.github.io/MuSiC, gh-pages commit
# 0f8e5aa): GSE50244 bulk islet read counts (ExpressionSet) and the EMTAB-5061 healthy single-cell reference
# (SingleCellExperiment, 6 donors), loaded unchanged.
main <- function(inp, params) {
  suppressPackageStartupMessages({ library(Biobase); library(SingleCellExperiment) })
  b <- readRDS(params$bulk)
  s <- readRDS(params$sc)
  Matrix::writeMM(as(counts(s), "CsparseMatrix"), params$sc_mtx)   # cells' counts, read back with scipy
  list(tables = list(bulk = as.data.frame(exprs(b)), pheno = as.data.frame(pData(b)),
                     cells = data.frame(cell_type = as.character(s$cellType), sample = as.character(s$sampleID),
                                        row.names = colnames(s)),
                     genes = data.frame(gene = rownames(s))),
       packages = character(0))
}
