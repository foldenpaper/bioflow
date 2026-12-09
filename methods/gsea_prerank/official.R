# Pre-ranked GSEA with fgsea (Korotkevich et al., bioRxiv 2016/2021), the multilevel algorithm for exact
# small p-values; NES, BH padj and leading edges come straight from fgsea. Gene sets run on params$n_cpus
# workers; fgsea draws one seed per call, so results do not depend on the worker count (tests/test_parallel.py).
main <- function(inp, params) {
  suppressPackageStartupMessages(library(fgsea))
  st <- inp$stats
  stats <- setNames(as.numeric(st$stat), rownames(st))
  pw <- lapply(inp$pathways, as.character)
  set.seed(params$seed)
  res <- fgsea(pathways = pw, stats = stats, minSize = params$min_size, maxSize = params$max_size,
               eps = 0, BPPARAM = bioflow_bpparam())
  res <- as.data.frame(res)
  res$leadingEdge <- vapply(res$leadingEdge, function(x) paste(x, collapse = ";"), "")
  rownames(res) <- res$pathway
  list(tables = list(gsea = res), packages = "fgsea")
}
