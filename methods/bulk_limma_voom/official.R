# limma-voom (Law, Chen, Shi & Smyth 2014; Ritchie et al. 2015) with the authors' Bioconductor packages limma and
# edgeR, as in the limma User's Guide (RNA-seq chapter) and the RNAseq123 workflow: DGEList, filterByExpr,
# normLibSizes (TMM), voom (or voomWithQualityWeights), lmFit, eBayes (or treat), topTable / topTreat on the
# last design column.
main <- function(inp, params) {
  suppressPackageStartupMessages({ library(limma); library(edgeR) })
  y <- DGEList(counts = round(as.matrix(inp$counts)))          # genes x samples
  design <- as.matrix(inp$design)
  keep <- if (isTRUE(params$filter)) filterByExpr(y, design) else rep(TRUE, nrow(y))
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- normLibSizes(y, method = "TMM")
  v <- if (isTRUE(params$quality_weights)) voomWithQualityWeights(y, design) else voom(y, design)
  fit <- lmFit(v, design)
  co <- ncol(design)
  lfc <- as.numeric(params$treat_lfc)
  if (length(lfc) == 1 && !is.na(lfc) && lfc > 0) {
    fit <- treat(fit, fc = 2^lfc, robust = isTRUE(params$robust))
    tab <- topTreat(fit, coef = co, number = Inf, sort.by = "none")
  } else {
    fit <- eBayes(fit, robust = isTRUE(params$robust))
    tab <- topTable(fit, coef = co, number = Inf, sort.by = "none")
  }
  w <- if (is.null(v$targets$sample.weights)) NULL else as.list(setNames(v$targets$sample.weights, colnames(v)))
  list(tables = list(tt = tab[, c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val")]),
       values = list(n_filtered = sum(!keep), df_prior = fit$df.prior[1], sample_weights = w),
       packages = c("limma", "edgeR"))
}
