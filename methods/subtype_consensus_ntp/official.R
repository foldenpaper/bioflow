# Consensus clustering (Wilkerson & Hayes 2010; Bioconductor ConsensusClusterPlus, its defaults hc + pearson:
# its k-means path with pFeature < 1 stops with "the condition has length > 1" on R >= 4.2, still in 1.78) and
# Nearest Template Prediction (Hoshida 2010; CMScaller::ntp, github Lothelab/CMScaller).
main <- function(inp, params) {
  if (params$step == "consensus") {
    suppressPackageStartupMessages(library(ConsensusClusterPlus))
    d <- t(as.matrix(inp$Z))                     # features x samples, z-scored top-variable features
    res <- ConsensusClusterPlus(d, maxK = params$max_k, reps = params$reps, pItem = params$p_item,
                                pFeature = params$p_feature, clusterAlg = "hc", distance = "pearson",
                                seed = params$seed, plot = NULL, verbose = FALSE)
    out <- list()
    for (k in params$k_values) {
      out[[paste0("cm", k)]] <- as.data.frame(res[[k]]$consensusMatrix)
      out[[paste0("cl", k)]] <- data.frame(cluster = res[[k]]$consensusClass, row.names = colnames(d))
    }
    return(list(tables = out, packages = "ConsensusClusterPlus"))
  }
  suppressPackageStartupMessages(library(CMScaller))
  emat <- t(as.matrix(inp$X))                    # features x samples
  tm <- data.frame(class = factor(inp$tmpl_class, levels = unique(inp$tmpl_class)),
                   probe = as.character(inp$tmpl_probe))
  r <- ntp(emat, tm, nPerm = params$n_perm, distance = "cosine", nCores = 1, seed = params$seed,
           verbose = FALSE, doPlot = FALSE)
  r$prediction <- as.character(r$prediction)
  list(tables = list(ntp = r), packages = "CMScaller")
}
