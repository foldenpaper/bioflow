# UCell (Andreatta & Carmona 2021) and AUCell (Aibar et al. 2017) with the authors' Bioconductor packages.
main <- function(inp, params) {
  X <- Matrix::t(inp$X)                        # genes x cells
  out <- list(); pk <- character(0)
  if (params$method %in% c("ucell", "both")) {
    suppressPackageStartupMessages(library(UCell))
    feats <- lapply(inp$ucell_sets, as.character)
    u <- ScoreSignatures_UCell(X, features = feats, maxRank = params$max_rank, w_neg = params$w_neg,
                               name = "", ncores = 1)
    out$ucell <- as.data.frame(as.matrix(u))
    pk <- c(pk, "UCell")
  }
  if (params$method %in% c("aucell", "both")) {
    suppressPackageStartupMessages(library(AUCell))
    set.seed(params$seed)                      # AUCell breaks rank ties at random
    rk <- AUCell_buildRankings(X, plotStats = FALSE, verbose = FALSE)
    auc <- AUCell_calcAUC(lapply(inp$aucell_sets, as.character), rk,
                          aucMaxRank = params$auc_max_rank, verbose = FALSE)
    out$aucell <- as.data.frame(t(getAUC(auc)))
    pk <- c(pk, "AUCell")
  }
  list(tables = out, packages = pk)
}
