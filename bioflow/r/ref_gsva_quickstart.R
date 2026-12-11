# Reference for bioflow verify-official: the GSVA vignette quick start call, gsva(gsvaParam(y, geneSets)),
# or ssgseaParam(y, geneSets) for the ssGSEA case, on the same matrix and sets as the card.
main <- function(inp, params) {
  suppressPackageStartupMessages(library(GSVA))
  y <- t(as.matrix(inp$values))
  geneSets <- split(as.character(inp$sets$gene), inp$sets$set)
  par <- if (identical(params$method, "ssgsea")) ssgseaParam(y, geneSets) else gsvaParam(y, geneSets)
  es <- gsva(par, verbose = FALSE)
  long <- as.data.frame(as.table(es))
  names(long) <- c("set", "sample", "score")
  rownames(long) <- paste(long$set, long$sample, sep = "|")
  tabs <- list(res = long)
  if (isTRUE(params$limma)) {  # the vignette's limma step: group factor as in the quick start
    suppressPackageStartupMessages(library(limma))
    mod <- model.matrix(~ factor(inp$samples$condition))
    fit <- eBayes(lmFit(es, mod))
    tabs$limma <- topTable(fit, coef = 2, number = Inf)
  }
  list(tables = tabs, packages = c("GSVA", if (isTRUE(params$limma)) "limma"))
}
