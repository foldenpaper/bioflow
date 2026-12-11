# Reference data for bioflow verify-official: sva's ComBat_seq help-page example (50 x 8 negative-binomial counts,
# batch 1 / 2, group 0 / 1; set.seed(123) added so it can be rebuilt) and variancePartition's varPartData
# (geneExpr 200 genes x 100 samples, info with Age, Individual, Tissue, Batch), loaded unchanged.
main <- function(inp, params) {
  if (params$which == "combatseq") {
    set.seed(123)
    count_matrix <- matrix(rnbinom(400, size = 10, prob = 0.1), nrow = 50, ncol = 8)
    rownames(count_matrix) <- paste0("g", 1:50); colnames(count_matrix) <- paste0("s", 1:8)
    obs <- data.frame(batch = as.character(c(rep(1, 4), rep(2, 4))), condition = as.character(rep(c(0, 1), 4)),
                      row.names = colnames(count_matrix))
    return(list(tables = list(x = as.data.frame(t(count_matrix)), obs = obs), packages = character(0)))
  }
  suppressPackageStartupMessages(library(variancePartition))
  data(varPartData, package = "variancePartition", envir = environment())
  obs <- data.frame(Age = info$Age, Individual = as.character(info$Individual),
                    Tissue = as.character(info$Tissue), Batch = as.character(info$Batch), row.names = rownames(info))
  lev <- do.call(rbind, lapply(c("Individual", "Tissue", "Batch"), function(v)
    data.frame(variable = v, level = levels(info[[v]]))))   # factor levels as stored, kept as categories
  list(tables = list(x = as.data.frame(t(geneExpr)), obs = obs, levels = lev), packages = "variancePartition")
}
