# Reference for bioflow verify-official: the WGCNA tutorials "Network analysis of liver expression data in female
# mice" 01 (data input, the tutorial's sample cut at height 15), 02 (automatic network construction, power 6) and
# 03 (module-trait relationships, module membership and gene significance for body weight), run as written on the
# tutorial's FemaleLiver-Data files (pinned copy fetched by bioflow.refdata.wgcna_female_liver).
main <- function(inp, params) {
  suppressPackageStartupMessages(library(WGCNA))
  options(stringsAsFactors = FALSE)
  d <- inp$files$dir
  # 01 data input
  femData <- read.csv(file.path(d, "LiverFemale3600.csv"))
  datExpr0 <- as.data.frame(t(femData[, -c(1:8)]))
  names(datExpr0) <- femData$substanceBXH
  rownames(datExpr0) <- names(femData)[-c(1:8)]
  gsg <- goodSamplesGenes(datExpr0, verbose = 0)
  if (!gsg$allOK) datExpr0 <- datExpr0[gsg$goodSamples, gsg$goodGenes]
  sampleTree <- hclust(dist(datExpr0), method = "average")
  clust <- cutreeStatic(sampleTree, cutHeight = 15, minSize = 10)
  datExpr <- datExpr0[clust == 1, ]
  traitData <- read.csv(file.path(d, "ClinicalTraits.csv"))
  allTraits <- traitData[, -c(31, 16)]
  allTraits <- allTraits[, c(2, 11:36)]
  traitRows <- match(rownames(datExpr), allTraits$Mice)
  datTraits <- allTraits[traitRows, -1]
  rownames(datTraits) <- allTraits[traitRows, 1]
  # 02 automatic network construction
  if (!is.null(params$n_threads) && params$n_threads > 1) allowWGCNAThreads(params$n_threads) else disableWGCNAThreads()
  net <- blockwiseModules(datExpr, power = 6, TOMType = "unsigned", minModuleSize = 30, reassignThreshold = 0,
                          mergeCutHeight = 0.25, numericLabels = TRUE, pamRespectsDendro = FALSE, verbose = 0)
  moduleLabels <- net$colors
  moduleColors <- labels2colors(net$colors)
  # 03 relate modules to traits
  nSamples <- nrow(datExpr)
  MEs <- orderMEs(moduleEigengenes(datExpr, moduleColors)$eigengenes)
  moduleTraitCor <- cor(MEs, datTraits, use = "p")
  moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nSamples)
  mt <- expand.grid(module = rownames(moduleTraitCor), trait = colnames(moduleTraitCor), stringsAsFactors = FALSE)
  mt$cor <- moduleTraitCor[cbind(mt$module, mt$trait)]
  mt$pvalue <- moduleTraitPvalue[cbind(mt$module, mt$trait)]
  rownames(mt) <- paste(mt$module, mt$trait, sep = "|")
  weight <- as.data.frame(datTraits$weight_g); names(weight) <- "weight"
  geneModuleMembership <- as.data.frame(cor(datExpr, MEs, use = "p"))
  geneTraitSignificance <- as.data.frame(cor(datExpr, weight, use = "p"))
  own <- match(paste0("ME", moduleColors), names(geneModuleMembership))
  mm <- data.frame(MM = as.matrix(geneModuleMembership)[cbind(seq_along(own), own)],
                   GS = geneTraitSignificance[, 1], row.names = names(datExpr))
  genes <- data.frame(module = as.integer(moduleLabels), color = moduleColors, row.names = names(datExpr))
  list(tables = list(res = genes, module_trait = mt, membership = mm), packages = "WGCNA")
}
