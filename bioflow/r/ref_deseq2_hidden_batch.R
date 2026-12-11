# Reference for bioflow verify-official: "Removing hidden batch effects" of the Bioconductor rnaseqGene workflow
# (Love, Anders, Kim & Huber, F1000Research 2015/2016), on the counts and samples the card got, with no known
# covariate ("suppose we did not know there were different cell lines"): svaseq with mod ~ dex, mod0 ~ 1,
# n.sv = 2, or RUVg with k = 2 and empirical controls = genes with first-pass p > 0.1; then DESeq with
# design ~ SV1 + SV2 + dex (or ~ W_1 + W_2 + dex) and results(contrast).
main <- function(inp, params) {
  suppressPackageStartupMessages(library(DESeq2))
  coldata <- inp$samples
  coldata$dex <- factor(coldata[[params$condition]], levels = c(params$reference, params$treated))
  dds <- DESeqDataSetFromMatrix(countData = round(as.matrix(inp$counts)), colData = coldata, design = ~ dex)
  if (params$method == "svaseq") {
    suppressPackageStartupMessages(library(sva))
    dds <- estimateSizeFactors(dds)
    dat  <- counts(dds, normalized = TRUE)
    idx  <- rowMeans(dat) > 1
    dat  <- dat[idx, ]
    mod  <- model.matrix(~ dex, colData(dds))
    mod0 <- model.matrix(~   1, colData(dds))
    svseq <- svaseq(dat, mod, mod0, n.sv = 2)
    ddssva <- dds
    ddssva$SV1 <- svseq$sv[, 1]
    ddssva$SV2 <- svseq$sv[, 2]
    design(ddssva) <- ~ SV1 + SV2 + dex
    d <- ddssva
  } else {
    suppressPackageStartupMessages(library(RUVSeq))
    res <- results(DESeq(dds, quiet = TRUE))
    set <- newSeqExpressionSet(counts(dds))
    idx  <- rowSums(counts(set) > 5) >= 2
    set  <- set[idx, ]
    set <- betweenLaneNormalization(set, which = "upper")
    not.sig <- rownames(res)[which(res$pvalue > .1)]
    empirical <- rownames(set)[ rownames(set) %in% not.sig ]
    set <- RUVg(set, empirical, k = 2)
    ddsruv <- dds
    ddsruv$W1 <- set$W_1
    ddsruv$W2 <- set$W_2
    design(ddsruv) <- ~ W1 + W2 + dex
    d <- ddsruv
  }
  d <- DESeq(d, quiet = TRUE)
  res <- results(d, contrast = c("dex", params$treated, params$reference))
  list(tables = list(res = as.data.frame(res)), packages = c("DESeq2", if (params$method == "svaseq") "sva" else "RUVSeq"))
}
