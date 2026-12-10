# Reference for bioflow verify-official: the three-group rescue analysis written from the vignettes on the same
# counts: the DESeq2 vignette twice (model vs control, drug vs model; ~ covariates + condition), the rescue
# bookkeeping, RRHO2_initialize as in the RRHO2 vignette (signed -log10 p, log10.ind = TRUE), and the Mfuzz vignette
# (ExpressionSet of group means of the blind VST, filter.std, standardise, mestimate, set.seed, mfuzz).
main <- function(inp, params) {
  suppressPackageStartupMessages({ library(DESeq2); library(RRHO2); library(Mfuzz) })
  s <- inp$samples
  covs <- as.character(unlist(params$covariates))
  cts <- round(as.matrix(inp$counts))
  de <- function(t, r) {
    keep <- s[[params$condition]] %in% c(t, r)
    cd <- data.frame(row.names = rownames(s)[keep])
    for (cv in covs) cd[[cv]] <- factor(s[[cv]][keep])
    cd$condition <- factor(s[[params$condition]][keep], levels = c(r, t))
    dds <- DESeqDataSetFromMatrix(cts[, keep], cd, as.formula(paste("~", paste(c(covs, "condition"), collapse = " + "))))
    dds <- DESeq(dds, quiet = TRUE)
    as.data.frame(results(dds, contrast = c("condition", t, r), alpha = params$alpha))
  }
  r1 <- de(params$model, params$control)
  r2 <- de(params$drug, params$model)
  g <- rownames(cts)
  s1 <- !is.na(r1[g, "padj"]) & r1[g, "padj"] < params$alpha
  s2 <- !is.na(r2[g, "padj"]) & r2[g, "padj"] < params$alpha
  opp <- sign(r1[g, "log2FoldChange"]) == -sign(r2[g, "log2FoldChange"])
  opp[is.na(opp)] <- FALSE
  res <- data.frame(row.names = g, rescued = as.integer(s1 & s2 & opp),
                    recovery_pct = ifelse(s1, -r2[g, "log2FoldChange"] / r1[g, "log2FoldChange"] * 100, NA))
  # RRHO2 vignette
  d1 <- -log10(pmax(r1[g, "pvalue"], 1e-300)) * sign(r1[g, "log2FoldChange"])
  d2 <- -log10(pmax(r2[g, "pvalue"], 1e-300)) * sign(r2[g, "log2FoldChange"])
  ok <- !is.na(d1) & !is.na(d2)
  obj <- RRHO2_initialize(data.frame(Genes = g[ok], DDE = d1[ok], stringsAsFactors = FALSE),
                          data.frame(Genes = g[ok], DDE = d2[ok], stringsAsFactors = FALSE),
                          labels = c("model_vs_control", "drug_vs_model"), log10.ind = TRUE)
  for (q in c("ud", "du")) res[[paste0("rrho_", q)]] <- as.integer(g %in% obj[[paste0("genelist_", q)]][[paste0("gene_list_overlap_", q)]])
  # Mfuzz vignette on the group means of the blind VST of the DE genes
  v <- assay(vst(DESeqDataSetFromMatrix(cts, data.frame(row.names = colnames(cts), x = rep(1, ncol(cts))), ~ 1), blind = TRUE))
  grp <- s[[params$condition]]
  M <- sapply(c(params$control, params$model, params$drug), function(k) rowMeans(v[, grp == k, drop = FALSE]))
  M <- M[g[s1 | s2], , drop = FALSE]
  eset <- filter.std(new("ExpressionSet", exprs = M), min.std = 0, visu = FALSE)
  eset.s <- standardise(eset)
  m1 <- mestimate(eset.s)
  set.seed(1)
  cl <- mfuzz(eset.s, c = 6, m = m1)
  res$mfuzz_cluster <- NA
  res[names(cl$cluster), "mfuzz_cluster"] <- cl$cluster
  list(tables = list(res = res), packages = c("DESeq2", "RRHO2", "Mfuzz"))
}
