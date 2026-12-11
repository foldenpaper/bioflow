# DESeq2 (Love, Huber & Anders 2014) with the authors' Bioconductor package, as in the vignette:
# DESeqDataSetFromMatrix(design = ~ covariates + condition), DESeq, results(contrast, alpha), lfcShrink.
# Small cards (parts, all off by default), each the way its official source writes it:
#   hidden_batch  rnaseqGene workflow "Removing hidden batch effects": sva::svaseq (n.sv surrogate variables of the
#                 normalized counts with rowMeans > 1, mod = full design, mod0 = design without condition) or
#                 RUVSeq::RUVg (k factors, upper-quartile normalized, empirical controls = genes with first-pass
#                 Wald p > 0.1); the factors enter the design before the covariates and condition.
#   ihw           DESeq2 vignette "Independent hypothesis weighting": results(dds, filterFun = IHW::ihw).
#   lrt           DESeq2 vignette "Likelihood ratio test": DESeq(test = "LRT", reduced = ~ covariates) on all
#                 samples and all condition levels (any change across groups or time points).
main <- function(inp, params) {
  suppressPackageStartupMessages(library(DESeq2))
  cts <- round(as.matrix(inp$counts))                                  # genes x samples
  coldata <- inp$samples
  covs <- as.character(unlist(params$covariates))
  for (cv in as.character(unlist(params$factors))) coldata[[cv]] <- factor(coldata[[cv]])  # others stay numeric
  coldata$condition <- factor(coldata$condition, levels = c(params$reference, params$treated))
  form <- function(terms) as.formula(paste("~", if (length(terms)) paste(terms, collapse = " + ") else "1"))
  design <- form(c(covs, "condition"))
  dds <- DESeqDataSetFromMatrix(countData = cts, colData = coldata, design = design)
  multi <- isTRUE(as.integer(params$n_cpus) > 1L)                     # BiocParallel workers (bioflow_bpparam)
  run_deseq <- function(d, ...) if (multi) DESeq(d, quiet = TRUE, parallel = TRUE, BPPARAM = bioflow_bpparam(), ...)
                                else DESeq(d, quiet = TRUE, ...)
  contrast <- c("condition", params$treated, params$reference)
  hidden <- as.character(if (is.null(params$hidden_batch)) "" else params$hidden_batch)
  factors_tab <- NULL
  if (hidden == "svaseq") {
    suppressPackageStartupMessages(library(sva))
    dds <- estimateSizeFactors(dds)
    dat <- counts(dds, normalized = TRUE)
    idx <- rowMeans(dat) > 1
    dat <- dat[idx, ]
    mod <- model.matrix(design, colData(dds))
    mod0 <- model.matrix(form(covs), colData(dds))
    svseq <- svaseq(dat, mod, mod0, n.sv = as.integer(params$n_factors))
    sv <- as.matrix(svseq$sv)
    colnames(sv) <- paste0("SV", seq_len(ncol(sv)))
  } else if (hidden == "ruvg") {
    suppressPackageStartupMessages(library(RUVSeq))
    first <- results(run_deseq(dds), contrast = contrast)
    set <- newSeqExpressionSet(counts(dds))
    idx <- rowSums(counts(set) > 5) >= 2
    set <- set[idx, ]
    set <- EDASeq::betweenLaneNormalization(set, which = "upper")
    not.sig <- rownames(first)[which(first$pvalue > .1)]
    empirical <- rownames(set)[rownames(set) %in% not.sig]
    set <- RUVg(set, empirical, k = as.integer(params$n_factors))
    sv <- as.matrix(pData(set)[, grep("^W_", colnames(pData(set))), drop = FALSE])
  }
  if (hidden %in% c("svaseq", "ruvg")) {
    for (k in colnames(sv)) colData(dds)[[k]] <- sv[, k]
    design <- form(c(colnames(sv), covs, "condition"))
    design(dds) <- design
    factors_tab <- data.frame(sv, row.names = colnames(dds), check.names = FALSE)
  }
  dds <- run_deseq(dds)
  res <- results(dds, contrast = contrast, alpha = params$alpha)
  tab <- as.data.frame(res)
  if (isTRUE(params$ihw)) {
    suppressPackageStartupMessages(library(IHW))
    set.seed(as.integer(params$seed))                                  # ihw draws its folds at random
    resIHW <- results(dds, contrast = contrast, alpha = params$alpha, filterFun = ihw)
    tab$padj_bh <- tab$padj
    tab$padj <- resIHW$padj
    tab$ihw_weight <- resIHW$weight
  }
  shrink_type <- ""
  if (isTRUE(params$shrink_lfc)) {
    coef <- tail(resultsNames(dds), 1)                                 # condition_<treated>_vs_<reference>
    shrink_type <- if (requireNamespace("apeglm", quietly = TRUE)) "apeglm" else "normal"
    shr <- if (shrink_type == "apeglm") lfcShrink(dds, coef = coef, type = "apeglm", quiet = TRUE)
           else lfcShrink(dds, contrast = contrast, res = res, type = "normal", quiet = TRUE)
    tab$log2FC_shrunk <- shr$log2FoldChange
    tab$lfcSE_shrunk <- shr$lfcSE
  }
  tables <- list(res = tab, size_factors = data.frame(size_factor = sizeFactors(dds), row.names = colnames(dds)),
                 dispersion = data.frame(row.names = rownames(dds), baseMean = mcols(dds)$baseMean,
                                         gene_est = mcols(dds)$dispGeneEst, fitted = mcols(dds)$dispFit,
                                         final = dispersions(dds)))
  if (!is.null(factors_tab)) tables$hidden_factors <- factors_tab
  if (isTRUE(params$lrt)) {
    ca <- inp$samples_all
    for (cv in as.character(unlist(params$factors))) ca[[cv]] <- factor(ca[[cv]])
    ca$condition <- factor(ca$condition, levels = unique(c(params$reference, unlist(params$levels))))
    reduced <- form(as.character(unlist(params$lrt_reduced)))
    d2 <- DESeqDataSetFromMatrix(countData = round(as.matrix(inp$counts_all)), colData = ca,
                                 design = form(c(covs, "condition")))
    d2 <- run_deseq(d2, test = "LRT", reduced = reduced)
    r2 <- results(d2, alpha = params$alpha)
    tables$lrt <- as.data.frame(r2)[, c("baseMean", "stat", "pvalue", "padj")]
  }
  list(tables = tables,
       values = list(shrink_type = shrink_type, design = paste(deparse(design), collapse = ""),
                     hidden_batch = hidden, ihw = isTRUE(params$ihw), lrt = isTRUE(params$lrt)),
       packages = c("DESeq2", if (shrink_type == "apeglm") "apeglm", if (hidden == "svaseq") "sva",
                    if (hidden == "ruvg") "RUVSeq", if (isTRUE(params$ihw)) "IHW"))
}
