# Reference for bioflow verify-official: ssGSEA as the GSVA vignette runs it (ssgseaParam(expr, geneSets) then
# gsva()), on log2(TPM + 1) of the Racle et al. 2017 data with the 28 immune metagene sets of Charoentong et al.
# 2017 (Table S6).
main <- function(inp, params) {
  X <- t(as.matrix(inp$values))                    # genes x samples (TPM)
  X <- X[!duplicated(rownames(X)), , drop = FALSE]
  sets <- split(as.character(inp$sets$gene), as.character(inp$sets$set))
  r <- as.matrix(GSVA::gsva(GSVA::ssgseaParam(log2(X + 1), sets), verbose = FALSE))
  long <- expand.grid(cell_type = rownames(r), sample = colnames(r), stringsAsFactors = FALSE)
  long$score <- r[cbind(long$cell_type, long$sample)]
  rownames(long) <- paste("ssgsea28", long$sample, long$cell_type, sep = "|")
  list(tables = list(res = long), packages = "GSVA")
}
