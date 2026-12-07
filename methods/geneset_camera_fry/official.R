# CAMERA (Wu & Smyth 2012) and fry (Wu et al. 2010; limma) with the authors' Bioconductor package limma.
main <- function(inp, params) {
  suppressPackageStartupMessages(library(limma))
  y <- t(as.matrix(inp$X))                      # genes x samples
  design <- as.matrix(inp$design)
  idx <- ids2indices(lapply(inp$sets, as.character), rownames(y), remove.empty = TRUE)
  ctr <- ncol(design)                            # treatment indicator is the last design column
  out <- list()
  if (params$method %in% c("camera", "both")) {
    igc <- if (is.null(params$inter_gene_cor)) NA else params$inter_gene_cor
    out$camera <- camera(y, idx, design, contrast = ctr, inter.gene.cor = igc,
                         allow.neg.cor = isTRUE(params$allow_neg_cor), sort = TRUE)
  }
  if (params$method %in% c("fry", "both")) out$fry <- fry(y, idx, design, contrast = ctr, sort = "directional")
  list(tables = out, packages = "limma")
}
