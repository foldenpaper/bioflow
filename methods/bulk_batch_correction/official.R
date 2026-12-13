# Batch effect in bulk RNA-seq with the packages' own calls: sva ComBat_seq on raw counts (negative-binomial
# empirical Bayes, the condition kept as group), DESeq2 varianceStabilizingTransformation of the corrected counts,
# variancePartition fitExtractVarPartModel (share of each gene's variance by condition, batch, covariates) and
# DESeq2 plotPCA(returnData = TRUE), each before and after the correction.
vp_long <- function(vp, label) {
  m <- as.data.frame(vp)
  data.frame(gene = rep(rownames(m), ncol(m)), variable = rep(colnames(m), each = nrow(m)),
             fraction = unlist(m, use.names = FALSE), data = label)
}
main <- function(inp, params) {
  parts <- unlist(params$parts)
  s <- inp$samples
  out <- list(); used <- character(0)
  vst_list <- list(before = as.matrix(inp$vst))
  if ("combat_seq" %in% parts) {
    suppressPackageStartupMessages({library(sva); library(DESeq2)})
    counts <- round(as.matrix(inp$counts))
    grp <- if (isTRUE(params$keep_condition)) as.character(s$condition) else NULL
    adj <- ComBat_seq(counts, batch = as.character(s$batch), group = grp, full_mod = isTRUE(params$keep_condition),
                      shrink = isTRUE(params$shrink))
    storage.mode(adj) <- "double"
    out$counts_corrected <- as.data.frame(adj)
    v <- varianceStabilizingTransformation(round(adj), blind = TRUE)   # a matrix in, a matrix out
    out$vst_corrected <- as.data.frame(v)
    vst_list$after <- v
    used <- c(used, "sva", "DESeq2")
  }
  if ("variance_partition" %in% parts) {
    suppressPackageStartupMessages(library(variancePartition))
    info <- s
    rand <- unlist(params$random); fixed <- unlist(params$fixed)
    for (r in rand) info[[r]] <- factor(as.character(info[[r]]), levels = unlist(params$levels[[r]]))
    bt <- function(v) ifelse(make.names(v) == v, v, paste0("`", gsub("`", "", v, fixed = TRUE), "`"))
    terms <- c(bt(fixed), if (length(rand)) paste0("(1|", bt(rand), ")"))
    form <- as.formula(paste("~", paste(terms, collapse = " + ")))
    vp_genes <- rownames(vst_list$before)
    if (!is.null(params$max_genes_varpart) && length(vp_genes) > params$max_genes_varpart) {
      vars <- apply(vst_list$before, 1, stats::var)
      vp_genes <- vp_genes[order(vars, decreasing = TRUE)[seq_len(params$max_genes_varpart)]]
    }
    res <- list()
    for (k in names(vst_list)) {
      vp <- fitExtractVarPartModel(vst_list[[k]][vp_genes, , drop = FALSE], form, info,
                                   BPPARAM = bioflow_bpparam(params$n_cpus))
      res[[k]] <- vp_long(vp, k)
    }
    out$varpart <- do.call(rbind, res)
    used <- c(used, "variancePartition")
  }
  if ("pca" %in% parts) {
    suppressPackageStartupMessages({library(DESeq2); library(SummarizedExperiment)})
    res <- list()
    for (k in names(vst_list)) {
      se <- SummarizedExperiment(assays = list(vst = vst_list[[k]]), colData = S4Vectors::DataFrame(s))
      d <- plotPCA(DESeqTransform(se), intgroup = c("condition", "batch"), ntop = params$ntop, returnData = TRUE)
      pv <- attr(d, "percentVar")
      res[[k]] <- data.frame(sample = rownames(d), PC1 = d$PC1, PC2 = d$PC2, condition = as.character(d$condition),
                             batch = as.character(d$batch), var_PC1 = 100 * pv[1], var_PC2 = 100 * pv[2], data = k)
    }
    out$pca <- do.call(rbind, res)
    used <- c(used, "DESeq2")
  }
  list(tables = out, packages = unique(used))
}
