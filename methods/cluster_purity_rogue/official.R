# ROGUE cluster purity (Liu et al., Nat Commun 2020) with the authors' R package ROGUE (github PaulingLiu/ROGUE):
# SE_fun -> ent.toli -> CalculateRogue for each cluster, as rogue() does per sample.
main <- function(inp, params) {
  suppressPackageStartupMessages({ library(ROGUE); library(dplyr) })
  expr <- as.matrix(Matrix::t(inp$X))            # genes x cells, raw counts
  labels <- as.character(inp$labels)
  k <- if (is.null(params$k_const)) NULL else params$k_const
  rows <- list()
  for (cl in unique(labels)) {
    m <- which(labels == cl)
    if (length(m) < params$min_cells) {
      rows[[cl]] <- data.frame(cluster = cl, n_cells = length(m), n_sig_genes = 0, sum_ds = 0, rogue = NA)
      next
    }
    sub <- expr[, m, drop = FALSE]
    ent <- SE_fun(sub, span = params$span, r = params$r)
    ent <- ent.toli(ent, sub, n = params$remove_outlier_n, span = params$span, r = params$r)
    sig <- ent$p.adj < params$fdr_thresh & ent$p.value < params$fdr_thresh
    rg <- CalculateRogue(ent, platform = params$platform, cutoff = params$fdr_thresh, k = k)
    rows[[cl]] <- data.frame(cluster = cl, n_cells = length(m), n_sig_genes = sum(sig),
                             sum_ds = sum(abs(ent$ds[sig])), rogue = rg)
  }
  list(tables = list(res = do.call(rbind, rows)), packages = "ROGUE")
}
