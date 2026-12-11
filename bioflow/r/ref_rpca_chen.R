# Reference for bioflow verify-official: the robust PCA outlier protocol of Chen et al. 2020 (BMC Bioinformatics
# 21:269, doi 10.1186/s12859-020-03608-0): drop genes with fewer than 10 reads in total, DESeq2 blind rlog of all
# samples together, rrcov::PcaGrid and rrcov::PcaHubert (k = 2). Returns both calls per sample.
main <- function(inp, params) {
  suppressPackageStartupMessages({ library(DESeq2); library(rrcov) })
  cts <- round(as.matrix(inp$counts))
  cts <- cts[rowSums(cts) >= 10, , drop = FALSE]
  dds <- DESeqDataSetFromMatrix(cts, data.frame(row.names = colnames(cts), g = rep(1, ncol(cts))), design = ~ 1)
  m <- t(assay(rlog(dds, blind = TRUE)))
  out <- data.frame(grid = as.numeric(!PcaGrid(m, k = 2)@flag), hubert = as.numeric(!PcaHubert(m, k = 2)@flag),
                    row.names = rownames(m))
  list(tables = list(rpca = out), packages = c("DESeq2", "rrcov"))
}
