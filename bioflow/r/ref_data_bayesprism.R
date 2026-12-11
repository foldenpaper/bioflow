# Reference data for bioflow verify-official: the BayesPrism deconvolution tutorial's data
# (Danko-Lab/BayesPrism tutorial.dat/tutorial.gbm.rdata, commit 1905205): TCGA GBM bulk read counts (bk.dat) and
# the GBM single-cell reference (sc.dat, Smart-seq2 counts) with cell type and cell state labels, loaded unchanged;
# only the first n_bulk mixtures are kept to bound the Gibbs run time.
main <- function(inp, params) {
  load(params$rdata)
  bk <- bk.dat[seq_len(params$n_bulk), , drop = FALSE]
  # sc.dat is a dense 23793 x 60294 matrix (5.7 GB); made sparse in column blocks so the clean-up fits in memory
  # (cleanup.genes and select.gene.type only subset columns, so the values are the tutorial's)
  idx <- split(seq_len(ncol(sc.dat)), ceiling(seq_len(ncol(sc.dat)) / 5000))
  sc.sp <- do.call(cbind, lapply(idx, function(j) as(sc.dat[, j, drop = FALSE] + 0, "CsparseMatrix")))
  dimnames(sc.sp) <- dimnames(sc.dat)
  rm(sc.dat); invisible(gc())
  Matrix::writeMM(sc.sp, params$sc_mtx)          # cells x genes, read back with scipy
  list(tables = list(bulk = as.data.frame(bk),
                     cells = data.frame(cell_type = cell.type.labels, cell_state = cell.state.labels,
                                        row.names = rownames(sc.sp)),
                     genes = data.frame(gene = colnames(sc.sp))),
       packages = character(0))
}
