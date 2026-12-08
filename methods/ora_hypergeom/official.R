# Over-representation with clusterProfiler::enricher (Yu et al. 2012; Wu et al. 2021): one-sided
# hypergeometric test per set; background = the tested features passed as `universe`.
main <- function(inp, params) {
  suppressPackageStartupMessages(library(clusterProfiler))
  t2g <- data.frame(term = as.character(inp$net$source), gene = as.character(inp$net$target))
  universe <- as.character(unlist(inp$universe))
  out <- list()
  for (dir in names(inp$hits)) {
    hits <- as.character(unlist(inp$hits[[dir]]))
    if (!length(hits)) next
    e <- enricher(hits, universe = universe, TERM2GENE = t2g, minGSSize = params$min_size, maxGSSize = 1e6,
                  pvalueCutoff = 1, qvalueCutoff = 1, pAdjustMethod = "BH")
    if (is.null(e)) next
    r <- as.data.frame(e)
    if (!nrow(r)) next
    r$direction <- dir
    out[[dir]] <- r
  }
  res <- if (length(out)) do.call(rbind, out) else data.frame()
  rownames(res) <- NULL
  list(tables = list(ora = res), packages = "clusterProfiler")
}
