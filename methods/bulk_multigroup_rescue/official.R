# Three-group (control / model / drug) patterns with the authors' packages:
#  - rrho2: RRHO2::RRHO2_initialize (Cahill et al. 2018) on signed -log10 p lists of model vs control and
#    drug vs model, as in the RRHO2 vignette (log10.ind = TRUE, method "hyper", default step size);
#  - mfuzz: Mfuzz (Kumar & Futschik 2007) on the group means, as in the Mfuzz vignette: ExpressionSet,
#    filter.std(min.std = 0), standardise, mestimate, mfuzz(c, m) after set.seed.
main <- function(inp, params) {
  tabs <- list(); vals <- list(); pk <- character(0)
  if (isTRUE(params$rrho2)) {
    suppressPackageStartupMessages(library(RRHO2))
    l1 <- data.frame(Genes = rownames(inp$lists), DDE = inp$lists$model_vs_control, stringsAsFactors = FALSE)
    l2 <- data.frame(Genes = rownames(inp$lists), DDE = inp$lists$drug_vs_model, stringsAsFactors = FALSE)
    obj <- RRHO2::RRHO2_initialize(l1, l2, labels = c("model_vs_control", "drug_vs_model"), log10.ind = TRUE,
                                   method = params$rrho_method)
    for (q in c("uu", "dd", "ud", "du")) {
      gl <- obj[[paste0("genelist_", q)]]
      ov <- gl[[paste0("gene_list_overlap_", q)]]
      vals[[paste0("rrho_overlap_", q)]] <- length(ov)
      tabs[[paste0("rrho_genes_", q)]] <- data.frame(row.names = ov, quadrant = rep(q, length(ov)))
    }
    vals$rrho_max_log10p <- max(obj$hypermat, na.rm = TRUE)
    tabs$rrho_hypermat <- as.data.frame(obj$hypermat)
    pk <- c(pk, "RRHO2")
  }
  if (isTRUE(params$mfuzz)) {
    suppressPackageStartupMessages(library(Mfuzz))
    M <- as.matrix(inp$means)                                    # genes x groups (control, model, drug)
    eset <- new("ExpressionSet", exprs = M)
    eset <- Mfuzz::filter.std(eset, min.std = 0, visu = FALSE)
    eset.s <- Mfuzz::standardise(eset)
    m1 <- if (is.null(params$mfuzz_m)) Mfuzz::mestimate(eset.s) else as.numeric(params$mfuzz_m)
    set.seed(as.integer(params$seed))
    cl <- Mfuzz::mfuzz(eset.s, c = as.integer(params$mfuzz_c), m = m1)
    tabs$mfuzz_membership <- data.frame(cluster = cl$cluster, max_membership = apply(cl$membership, 1, max),
                                        row.names = rownames(cl$membership))
    cen <- as.data.frame(cl$centers); colnames(cen) <- colnames(M)
    tabs$mfuzz_centers <- cen
    vals$mfuzz_m <- m1
    pk <- c(pk, "Mfuzz")
  }
  list(tables = tabs, values = vals, packages = pk)
}
