# Reference for bioflow verify-official: MCP-counter / mMCP-counter called the way immunedeconv calls them
# (deconvolute_mcp_counter / deconvolute_mmcp_counter: log2(TPM + 1), HUGO symbols / Gene.Symbol, GCRm39).
main <- function(inp, params) {
  X <- as.matrix(inp$values)                       # genes x samples (TPM)
  X <- X[!duplicated(rownames(X)), , drop = FALSE]
  L <- log2(X + 1)
  if (identical(params$species, "mouse")) {
    s <- mMCPcounter::mMCPcounter.estimate(as.data.frame(L), features = "Gene.Symbol", genomeVersion = "GCRm39")
    m <- "mcpcounter"
  } else {
    s <- MCPcounter::MCPcounter.estimate(L, featuresType = "HUGO_symbols")
    m <- "mcpcounter"
  }
  s <- as.matrix(s)
  long <- expand.grid(cell_type = rownames(s), sample = colnames(s), stringsAsFactors = FALSE)
  long$score <- s[cbind(long$cell_type, long$sample)]
  rownames(long) <- paste(m, long$sample, long$cell_type, sep = "|")
  list(tables = list(res = long), packages = if (identical(params$species, "mouse")) "mMCPcounter" else "MCPcounter")
}
