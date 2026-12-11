# Reference for bioflow verify-official: the Wilcoxon rank-sum procedure of Li, Ge, Peng, Li & Li (Genome Biol
# 2022; 23:79), as their published notebook rpubs.com/LiYumei/806213: DGEList(counts, group = conditions),
# filterByExpr(y), calcNormFactors(y, method = "TMM"), cpm(y), wilcox.test(gene ~ conditions) per gene,
# p.adjust(method = "fdr"), log2(rowMeans(dataCon2) / rowMeans(dataCon1)). Only the file reading is replaced.
main <- function(inp, params) {
  suppressPackageStartupMessages(library(edgeR))
  readCount <- round(as.matrix(inp$counts))
  conditions <- factor(as.character(unlist(inp$samples[[params$condition]])),
                       levels = c(params$reference, params$treated))
  y <- DGEList(counts = readCount, group = conditions)
  keep <- filterByExpr(y)
  y <- y[keep, keep.lib.sizes = FALSE]
  y <- calcNormFactors(y, method = "TMM")
  count_norm <- cpm(y)
  count_norm <- as.data.frame(count_norm)
  pvalues <- sapply(1:nrow(count_norm), function(i) {
    data <- cbind.data.frame(gene = as.numeric(t(count_norm[i, ])), conditions)
    p <- wilcox.test(gene ~ conditions, data)$p.value
    return(p)
  })
  fdr <- p.adjust(pvalues, method = "fdr")
  conditionsLevel <- levels(conditions)
  dataCon1 <- count_norm[, c(which(conditions == conditionsLevel[1]))]
  dataCon2 <- count_norm[, c(which(conditions == conditionsLevel[2]))]
  foldChanges <- log2(rowMeans(dataCon2) / rowMeans(dataCon1))
  list(tables = list(res = data.frame(row.names = rownames(count_norm), log2foldChange = foldChanges,
                                      pValues = pvalues, FDR = fdr)), packages = "edgeR")
}
