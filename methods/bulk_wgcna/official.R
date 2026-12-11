# WGCNA (Langfelder & Horvath, BMC Bioinformatics 2008) as the authors' tutorials run it (FemaleLiver 01-03):
# goodSamplesGenes -> pickSoftThreshold -> blockwiseModules -> moduleEigengenes/orderMEs -> module-trait
# cor + corPvalueStudent -> module membership (kME) and gene significance.
main <- function(inp, params) {
  suppressPackageStartupMessages(library(WGCNA))
  options(stringsAsFactors = FALSE)
  m <- t(as.matrix(inp$expr))                          # samples x genes
  genes <- colnames(m)
  datExpr <- as.data.frame(m)
  if (!is.null(params$n_cpus) && params$n_cpus > 1) allowWGCNAThreads(params$n_cpus) else disableWGCNAThreads()
  gsg <- goodSamplesGenes(datExpr, verbose = 0)
  if (!gsg$allOK) { datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]; genes <- genes[gsg$goodGenes] }
  nSamples <- nrow(datExpr)
  powers <- unlist(params$powers)
  sft <- pickSoftThreshold(datExpr, powerVector = powers, RsquaredCut = params$rsquared_cut,
                           networkType = params$network_type, verbose = 0)
  power <- params$power
  source <- "user"
  if (is.null(power)) {
    power <- sft$powerEstimate; source <- "pickSoftThreshold"
    if (is.na(power)) {   # WGCNA FAQ: no scale-free fit -> power by sample size and network type
      signed <- params$network_type == "signed"
      power <- if (nSamples < 20) ifelse(signed, 18, 9) else if (nSamples < 30) ifelse(signed, 16, 8) else
               if (nSamples < 40) ifelse(signed, 14, 7) else ifelse(signed, 12, 6)
      source <- "WGCNA FAQ table (no scale-free fit)"
    }
  }
  net <- blockwiseModules(datExpr, power = power, networkType = params$network_type, TOMType = params$tom_type,
                          corType = params$cor_type, minModuleSize = params$min_module_size,
                          reassignThreshold = params$reassign_threshold, mergeCutHeight = params$merge_cut_height,
                          deepSplit = params$deep_split, maxBlockSize = params$max_block_size,
                          numericLabels = TRUE, pamRespectsDendro = params$pam_respects_dendro,
                          randomSeed = params$seed, verbose = 0)
  moduleColors <- labels2colors(net$colors)
  MEs <- orderMEs(moduleEigengenes(datExpr, moduleColors)$eigengenes)
  out <- list(genes = data.frame(gene = genes, module = as.integer(net$colors), color = moduleColors),
              mes = as.data.frame(MEs), sft = as.data.frame(sft$fitIndices))
  if (length(net$dendrograms) == 1) {                  # gene tree of a single block, for the dendrogram panel
    tr <- net$dendrograms[[1]]
    out$tree <- data.frame(a = tr$merge[, 1], b = tr$merge[, 2], height = tr$height)
  }
  traits <- inp$traits
  if (isTRUE(params$traits) && length(traits) && ncol(traits)) {
    datTraits <- traits[rownames(datExpr), , drop = FALSE]
    moduleTraitCor <- cor(MEs, datTraits, use = "p")
    moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nSamples)
    mt <- expand.grid(module = rownames(moduleTraitCor), trait = colnames(moduleTraitCor), stringsAsFactors = FALSE)
    mt$cor <- moduleTraitCor[cbind(mt$module, mt$trait)]
    mt$pvalue <- moduleTraitPvalue[cbind(mt$module, mt$trait)]
    mt$padj <- stats::p.adjust(mt$pvalue, method = "BH")
    out$module_trait <- mt
    if (isTRUE(params$membership) && nzchar(params$gs_trait)) {
      geneModuleMembership <- cor(datExpr, MEs, use = "p")
      MMPvalue <- corPvalueStudent(as.matrix(geneModuleMembership), nSamples)
      own <- match(paste0("ME", moduleColors), colnames(geneModuleMembership))
      gs <- cor(datExpr, datTraits[, params$gs_trait], use = "p")
      out$membership <- data.frame(gene = genes, color = moduleColors,
                                   MM = geneModuleMembership[cbind(seq_along(genes), own)],
                                   MM_pvalue = MMPvalue[cbind(seq_along(genes), own)],
                                   GS = as.numeric(gs), GS_pvalue = as.numeric(corPvalueStudent(gs, nSamples)))
    }
  }
  list(tables = out, values = list(power = power, power_source = source, n_samples = nSamples,
                                   n_genes = length(genes), r2_estimate = sft$powerEstimate),
       packages = "WGCNA")
}
