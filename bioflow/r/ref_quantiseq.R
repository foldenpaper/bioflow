# Reference for bioflow verify-official: the quantiseqr vignette ("using_quantiseqr", first example) on the same
# Racle et al. 2017 TPM the card got: run_quantiseq(signature_matrix = "TIL10", is_arraydata = FALSE,
# is_tumordata = TRUE, scale_mRNA = TRUE).
main <- function(inp, params) {
  X <- as.matrix(inp$values)                       # genes x samples (TPM)
  X <- X[!duplicated(rownames(X)), , drop = FALSE]
  q <- quantiseqr::run_quantiseq(expression_data = X, signature_matrix = "TIL10", is_arraydata = FALSE,
                                 is_tumordata = TRUE, scale_mRNA = TRUE)
  M <- t(as.matrix(q[, setdiff(colnames(q), "Sample")])); colnames(M) <- q$Sample
  long <- expand.grid(cell_type = rownames(M), sample = colnames(M), stringsAsFactors = FALSE)
  long$score <- M[cbind(long$cell_type, long$sample)]
  rownames(long) <- paste("quantiseq", long$sample, long$cell_type, sep = "|")
  list(tables = list(res = long), packages = "quantiseqr")
}
