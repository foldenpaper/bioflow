# Reference for bioflow verify-official: the fgsea vignette call (Korotkevich et al.):
# set.seed(42); fgsea(pathways, stats, minSize = 15, maxSize = 500), same ranks and pathways as the card.
main <- function(inp, params) {
  suppressPackageStartupMessages(library(fgsea))
  stats <- setNames(as.numeric(inp$stats$stat), rownames(inp$stats))
  pathways <- lapply(inp$pathways, as.character)
  set.seed(42)
  res <- as.data.frame(fgsea(pathways = pathways, stats = stats, minSize = 15, maxSize = 500))
  rownames(res) <- res$pathway
  res$leadingEdge <- NULL
  list(tables = list(res = res), packages = "fgsea")
}
