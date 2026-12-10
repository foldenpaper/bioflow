# Reference for bioflow verify-official: the DESeq2 vignette, the edgeR quasi-likelihood guide and the limma voom
# guide on the same counts and design, then genes called (padj < alpha) by all three in the same direction.
main <- function(inp, params) {
  suppressPackageStartupMessages({ library(DESeq2); library(edgeR); library(limma) })
  s <- inp$samples
  covs <- as.character(unlist(params$covariates))
  df <- data.frame(row.names = rownames(s))
  for (cv in covs) df[[cv]] <- factor(s[[cv]])
  df$condition <- factor(s[[params$condition]], levels = c(params$reference, params$treated))
  form <- as.formula(paste("~", paste(c(covs, "condition"), collapse = " + ")))
  cts <- round(as.matrix(inp$counts))
  # DESeq2 vignette
  dds <- DESeq(DESeqDataSetFromMatrix(cts, df, form), quiet = TRUE)
  r1 <- as.data.frame(results(dds, contrast = c("condition", params$treated, params$reference), alpha = params$alpha))
  # edgeR QL guide
  design <- model.matrix(form, data = df)
  y <- DGEList(counts = cts, group = df$condition)
  keep <- filterByExpr(y, design)
  y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
  y <- estimateDisp(y, design, robust = TRUE)
  r2 <- topTags(glmQLFTest(glmQLFit(y, design, robust = TRUE), coef = ncol(design)), n = Inf, sort.by = "none")$table
  # limma voom guide
  v <- voom(y, design)
  r3 <- topTable(eBayes(lmFit(v, design)), coef = ncol(design), number = Inf, sort.by = "none")
  g <- rownames(cts)
  call <- function(lfc, padj) { x <- ifelse(!is.na(padj) & padj < params$alpha, sign(lfc), 0); x[is.na(x)] <- 0; x }
  c1 <- call(r1[g, "log2FoldChange"], r1[g, "padj"])
  c2 <- call(r2[g, "logFC"], r2[g, "FDR"])
  c3 <- call(r3[g, "logFC"], r3[g, "adj.P.Val"])
  cons <- ifelse(c1 == c2 & c2 == c3, c1, 0)
  res <- data.frame(row.names = g, consensus = cons, logFC_edger = r2[g, "logFC"], padj_limma = r3[g, "adj.P.Val"],
                    padj_deseq2 = r1[g, "padj"])
  list(tables = list(res = res), packages = c("DESeq2", "edgeR", "limma"))
}
