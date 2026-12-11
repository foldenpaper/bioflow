# Immune and stromal cell estimates for bulk expression with the authors' packages:
#  - mcpcounter: MCPcounter::MCPcounter.estimate (Becht et al. 2016, human, HUGO symbols) or
#    mMCPcounter::mMCPcounter.estimate (Petitprez et al. 2020, mouse gene symbols), on log2(x + 1) values as
#    immunedeconv passes them;
#  - cibersort: the licensed CIBERSORT.R (Newman et al. 2015) with the user's signature matrix (LM22), through
#    immunedeconv::deconvolute_cibersort when immunedeconv is installed, else CIBERSORT() itself with
#    immunedeconv's RNA-seq settings (QN = FALSE, perm, absolute / sig.score).
#  - estimate: estimate::filterCommonGenes + estimate::estimateScore (Yoshihara et al. 2013): stromal, immune and
#    ESTIMATE scores (ssGSEA, rank based within each sample), tumour purity on the affymetrix platform only;
#  - quantiseq: quantiseqr::run_quantiseq (Finotello et al. 2019), TIL10 signature, mRNA scaling, absolute
#    fractions of 10 immune types plus "Other" (human);
#  - epic: EPIC::EPIC (Racle et al. 2017), TRef / BRef reference, absolute fractions incl. "otherCells" (human;
#    academic non-commercial licence, installed by the user, never by BioFlow).
#  - xcell: xCell::xCellAnalysis (Aran et al. 2017), 64 immune and stromal cell types plus ImmuneScore,
#    StromaScore and MicroenvironmentScore (human), rnaseq = TRUE for RNA-seq;
#  - ssgsea28: GSVA::ssgseaParam + GSVA::gsva (GSVA vignette) with the 28 immune cell metagenes of Charoentong
#    et al. 2017 (Table S6) on log2(x + 1).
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
  if (isTRUE(params$estimate)) {
    suppressPackageStartupMessages(library(estimate))
    fin <- tempfile(fileext = ".txt"); fgc <- tempfile(fileext = ".gct"); fout <- tempfile(fileext = ".gct")
    write.table(data.frame(GeneSymbol = rownames(X), X, check.names = FALSE), fin, sep = "\t", quote = FALSE,
                row.names = FALSE)
    estimate::filterCommonGenes(input.f = fin, output.f = fgc, id = "GeneSymbol")
    estimate::estimateScore(input.ds = fgc, output.ds = fout, platform = params$estimate_platform)
    e <- read.delim(fout, skip = 2, check.names = FALSE)
    M <- as.matrix(e[, -(1:2), drop = FALSE]); rownames(M) <- e$NAME
    stopifnot(ncol(M) == ncol(X))
    colnames(M) <- colnames(X)   # the GCT keeps the sample order; read.delim may have mangled the names
    tabs$estimate <- as.data.frame(M)
    pk <- c(pk, "estimate")
  }
  if (isTRUE(params$quantiseq)) {
    q <- quantiseqr::run_quantiseq(expression_data = X, signature_matrix = "TIL10", is_arraydata = FALSE,
                                   is_tumordata = isTRUE(params$is_tumor), scale_mRNA = TRUE)
    M <- t(as.matrix(q[, setdiff(colnames(q), "Sample"), drop = FALSE])); colnames(M) <- q$Sample
    tabs$quantiseq <- as.data.frame(M)
    pk <- c(pk, "quantiseqr")
  }
  if (isTRUE(params$epic)) {
    r <- EPIC::EPIC(bulk = X, reference = params$epic_reference)
    tabs$epic <- as.data.frame(t(r$cellFractions))
    pk <- c(pk, "EPIC")
  }
  if (isTRUE(params$xcell)) {
    suppressPackageStartupMessages(library(xCell))
    r <- xCell::xCellAnalysis(X, rnaseq = isTRUE(params$xcell_rnaseq), parallel.sz = as.integer(params$n_cpus))
    tabs$xcell <- as.data.frame(as.matrix(r))
    pk <- c(pk, "xCell")
  }
  if (isTRUE(params$ssgsea28)) {
    sets <- split(as.character(inp$sets$gene), as.character(inp$sets$set))
    sp <- GSVA::ssgseaParam(log2(X + 1), sets)
    tabs$ssgsea28 <- as.data.frame(as.matrix(GSVA::gsva(sp, verbose = FALSE, BPPARAM = bioflow_bpparam())))
    pk <- c(pk, "GSVA")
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
