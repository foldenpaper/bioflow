# Multiple Factor Analysis with FactoMineR::MFA (Escofier & Pages; Le, Josse & Husson 2008) on standardized
# blocks, and the RV coefficient test of FactoMineR::coeffRV between every pair of blocks.
main <- function(inp, params) {
  suppressPackageStartupMessages(library(FactoMineR))
  X <- as.data.frame(inp$X)
  sizes <- as.integer(unlist(inp$sizes)); names_b <- as.character(unlist(inp$names))
  res <- MFA(X, group = sizes, type = rep("s", length(sizes)), name.group = names_b,
             ncp = params$ncp, graph = FALSE)
  coord <- as.data.frame(res$ind$coord)
  colnames(coord) <- paste0("PC", seq_len(ncol(coord)))
  grp <- as.data.frame(t(res$group$coord)); rownames(grp) <- paste0("PC", seq_len(nrow(grp)))
  ends <- cumsum(sizes); starts <- ends - sizes + 1
  blk <- lapply(seq_along(sizes), function(i) scale(as.matrix(X[, starts[i]:ends[i], drop = FALSE])))
  rv <- list()
  for (i in seq_along(sizes)) for (j in seq_len(i - 1)) {
    r <- coeffRV(blk[[i]], blk[[j]])
    rv[[length(rv) + 1]] <- data.frame(layer = names_b[i], other = names_b[j], rv = r$rv, pvalue = r$p.value)
  }
  list(tables = list(coord = coord, group = grp, rv = if (length(rv)) do.call(rbind, rv) else data.frame()),
       values = list(eig = as.list(res$eig[, 2])), packages = "FactoMineR")
}
