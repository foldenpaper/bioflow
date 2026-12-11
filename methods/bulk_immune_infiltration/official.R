# Immune and stromal cell estimates for bulk expression with the authors' packages:
#  - mcpcounter: MCPcounter::MCPcounter.estimate (Becht et al. 2016, human, HUGO symbols) or
#    mMCPcounter::mMCPcounter.estimate (Petitprez et al. 2020, mouse gene symbols), on log2(x + 1) values as
#    immunedeconv passes them;
#  - cibersort: the licensed CIBERSORT.R (Newman et al. 2015) with the user's signature matrix (LM22), through
#    immunedeconv::deconvolute_cibersort when immunedeconv is installed, else CIBERSORT() itself with
#    immunedeconv's RNA-seq settings (QN = FALSE, perm, absolute / sig.score).
# Then, when two groups are given, stats::wilcox.test per cell type and stats::p.adjust (BH).
main <- function(inp, params) {
  X <- as.matrix(inp$expr)                                    # genes x samples, linear scale (TPM or CPM)
  tabs <- list(); vals <- list(); pk <- character(0)
  if (isTRUE(params$mcpcounter)) {
    L <- log2(X + 1)
    if (identical(params$species, "mouse")) {
      suppressPackageStartupMessages(library(mMCPcounter))
      s <- mMCPcounter::mMCPcounter.estimate(as.data.frame(L), features = "Gene.Symbol",
                                             genomeVersion = params$mouse_genome)
      pk <- c(pk, "mMCPcounter")
    } else {
      suppressPackageStartupMessages(library(MCPcounter))
      s <- MCPcounter::MCPcounter.estimate(L, featuresType = "HUGO_symbols")
      pk <- c(pk, "MCPcounter")
    }
    tabs$mcpcounter <- as.data.frame(as.matrix(s))           # cell types x samples
  }
  if (isTRUE(params$cibersort)) {
    if (requireNamespace("immunedeconv", quietly = TRUE)) {
      immunedeconv::set_cibersort_binary(params$cibersort_r)
      immunedeconv::set_cibersort_mat(params$cibersort_mat)
      r <- immunedeconv::deconvolute_cibersort(X, arrays = FALSE, absolute = isTRUE(params$absolute),
                                               perm = as.integer(params$perm))
      vals$cibersort_backend <- "immunedeconv::deconvolute_cibersort"
      pk <- c(pk, "immunedeconv")
    } else {
      e <- new.env(); sys.source(params$cibersort_r, envir = e)
      tmp <- tempfile(fileext = ".txt")
      write.table(data.frame(gene_symbol = rownames(X), X, check.names = FALSE), tmp, sep = "\t",
                  quote = FALSE, row.names = FALSE)
      args <- list(params$cibersort_mat, tmp, perm = as.integer(params$perm), QN = FALSE)
      if (isTRUE(params$absolute)) args <- c(args, list(absolute = TRUE, abs_method = "sig.score"))
      r <- do.call(e$CIBERSORT, args)
      r <- t(r[, !colnames(r) %in% c("RMSE", "P-value", "Correlation"), drop = FALSE])
      vals$cibersort_backend <- "CIBERSORT.R (sourced directly; immunedeconv not installed)"
    }
    tabs$cibersort <- as.data.frame(as.matrix(r))
  }
  g <- inp$groups
  if (!is.null(g) && length(params$treated) == 1) {
    rows <- list()
    for (m in names(tabs)) {
      M <- as.matrix(tabs[[m]])
      for (ct in rownames(M)) {
        a <- M[ct, g == params$treated]; b <- M[ct, g == params$reference]
        p <- tryCatch(stats::wilcox.test(a, b, exact = length(a) + length(b) < 50)$p.value, error = function(e) NA)
        rows[[length(rows) + 1]] <- data.frame(method = m, cell_type = ct, mean_treated = mean(a),
                                               mean_reference = mean(b), pvalue = p)
      }
    }
    tt <- do.call(rbind, rows)
    tt$padj <- ave(tt$pvalue, tt$method, FUN = function(p) stats::p.adjust(p, method = "BH"))
    tabs$test <- tt
  }
  list(tables = tabs, values = vals, packages = pk)
}
