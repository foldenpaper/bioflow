# Reference for bioflow verify-official, the packages' help-page examples: sva ComBat_seq(count_matrix, batch,
# group, full_mod = TRUE) and variancePartition fitExtractVarPartModel(geneExpr, ~ Age + (1|Individual) +
# (1|Tissue), info). Results in long form (gene|sample or gene|variable rows).
main <- function(inp, params) {
  if (params$which == "combatseq") {
    suppressPackageStartupMessages(library(sva))
    set.seed(123)
    count_matrix <- matrix(rnbinom(400, size = 10, prob = 0.1), nrow = 50, ncol = 8)
    rownames(count_matrix) <- paste0("g", 1:50); colnames(count_matrix) <- paste0("s", 1:8)
    batch <- c(rep(1, 4), rep(2, 4)); group <- rep(c(0, 1), 4)
    adj <- ComBat_seq(count_matrix, batch = batch, group = group, full_mod = TRUE)
    res <- data.frame(count = as.vector(adj),
                      row.names = paste(rep(rownames(adj), ncol(adj)), rep(colnames(adj), each = nrow(adj)), sep = "|"))
    return(list(tables = list(res = res), packages = "sva"))
  }
  suppressPackageStartupMessages(library(variancePartition))
  data(varPartData, package = "variancePartition", envir = environment())
  # the expression exactly as the card received it (varPartData's geneExpr after the JSON round trip, |change| <=
  # 5e-14, which alone moves lme4's optimum by ~3e-5); samples in the same order as info
  geneExpr <- as.matrix(inp$values)[rownames(geneExpr), colnames(geneExpr)]
  vp <- as.data.frame(fitExtractVarPartModel(geneExpr, ~ Age + (1 | Individual) + (1 | Tissue), info))
  res <- data.frame(fraction = unlist(vp, use.names = FALSE),
                    row.names = paste(rep(rownames(vp), ncol(vp)), rep(colnames(vp), each = nrow(vp)), sep = "|"))
  list(tables = list(res = res), packages = "variancePartition")
}
