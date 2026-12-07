# Scissor (Sun et al., Nat Biotechnol 2022) with the authors' R package (github sunduanchen/Scissor):
# Seurat SNN network (built inside Scissor) -> Scissor() -> reliability.test().
main <- function(inp, params) {
  suppressPackageStartupMessages({library(Scissor); library(Seurat); library(Matrix)})
  # Scissor's own non-Seurat path: the matrix is used as the expression (log-normalized in the tutorial) and
  # Scissor builds the SNN network itself (vst features, ScaleData, RunPCA, FindNeighbors dims 1:10).
  # A dgCMatrix, because Scissor tests class(sc_dataset) == "Seurat", which fails on a base matrix's two classes.
  options(Seurat.object.assay.version = "v3")        # Scissor was written for Seurat 4 assays (data slot = input)
  sc <- Matrix(t(as.matrix(inp$sc)), sparse = TRUE)  # genes x cells
  bulk <- t(as.matrix(inp$bulk))                     # genes x samples
  family <- params$family
  if (family == "cox") {
    phen <- as.matrix(inp$phenotype)              # time, status
    tag <- NULL
  } else {
    phen <- as.numeric(unlist(inp$phenotype))
    tag <- as.character(sort(unique(phen)))
  }
  alpha <- if (is.null(params$alpha)) NULL else as.numeric(params$alpha)
  tmp <- tempfile(fileext = ".RData")
  sink(tempfile())
  on.exit(sink(), add = TRUE)
  res <- Scissor(bulk, sc, phen, tag = tag, alpha = alpha, cutoff = params$cutoff, family = family,
                 Save_file = tmp)
  load(tmp)                                      # X, Y, network as Scissor built them
  rel <- list(statistic = NA_real_, p = NA_real_)
  n_sel <- length(res$Scissor_pos) + length(res$Scissor_neg)
  # With no cell selected every fold scores AUC 0.5, real and permuted alike, and reliability.test's
  # p = mean(background > statistic) comes out 0: there is nothing to test, so it is not run.
  if (params$n_perm > 0 && n_sel > 0) {
    rel <- reliability.test(X, Y, network, alpha = res$para$alpha, family = family, cell_num = n_sel,
                            n = params$n_perm, nfold = params$cv_folds)
  }
  coefs <- data.frame(beta = res$Coefs, row.names = colnames(X))
  list(tables = list(coefs = coefs),
       values = list(alpha = res$para$alpha, lambda = res$para$lambda, n_common_genes = nrow(Expression_bulk),
                     reliability_stat = rel$statistic, reliability_p = rel$p),
       packages = c("Scissor", "Seurat"))
}
