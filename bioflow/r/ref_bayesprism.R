# Reference for bioflow verify-official: BayesPrism (Chu et al. 2022) as its deconvolution tutorial
# (tutorial_deconvolution.Rmd) calls it, on the tutorial's own GBM data read from the pinned file
# bioflow.refdata.bayesprism_gbm fetched (SHA-256 checked), with the same first n_bulk mixtures the card got.
main <- function(inp, params) {
  suppressWarnings(suppressPackageStartupMessages(library(BayesPrism)))
  load(inp$files$rdata)
  bk.dat <- bk.dat[seq_len(inp$files$n_bulk), , drop = FALSE]
  # sc.dat is a dense 23793 x 60294 matrix (5.7 GB); made sparse in column blocks so the clean-up fits in memory
  # (cleanup.genes and select.gene.type only subset columns, so the values are the tutorial's)
  idx <- split(seq_len(ncol(sc.dat)), ceiling(seq_len(ncol(sc.dat)) / 5000))
  sc.sp <- do.call(cbind, lapply(idx, function(j) as(sc.dat[, j, drop = FALSE] + 0, "CsparseMatrix")))
  dimnames(sc.sp) <- dimnames(sc.dat)
  rm(sc.dat); invisible(gc())
  sink(tempfile()); on.exit(sink(), add = TRUE)
  sc.dat.filtered <- cleanup.genes(input = sc.sp, input.type = "count.matrix", species = "hs",
                                   gene.group = c("Rb", "Mrp", "other_Rb", "chrM", "MALAT1", "chrX", "chrY"),
                                   exp.cells = 5)
  sc.dat.filtered.pc <- as.matrix(select.gene.type(sc.dat.filtered, gene.type = "protein_coding"))
  myPrism <- new.prism(reference = sc.dat.filtered.pc, mixture = bk.dat, input.type = "count.matrix",
                       cell.type.labels = cell.type.labels, cell.state.labels = cell.state.labels, key = "tumor",
                       outlier.cut = 0.01, outlier.fraction = 0.1)
  bp.res <- run.prism(prism = myPrism, n.cores = params$n_cores)
  theta <- get.fraction(bp = bp.res, which.theta = "final", state.or.type = "type")
  long <- expand.grid(sample = rownames(theta), cell_type = colnames(theta), stringsAsFactors = FALSE)
  long$fraction <- theta[cbind(long$sample, long$cell_type)]
  rownames(long) <- paste(long$sample, long$cell_type, sep = "|")
  list(tables = list(res = long), packages = "BayesPrism")
}
