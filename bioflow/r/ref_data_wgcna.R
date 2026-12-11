# Reference data for bioflow verify-official: the WGCNA FemaleLiver tutorial, step 01 as written (expression of
# 3600 probes in female mouse livers, the tutorial's outlier cut at height 15, the clinical traits it keeps).
main <- function(inp, params) {
  suppressPackageStartupMessages(library(WGCNA))
  options(stringsAsFactors = FALSE)
  d <- params$dir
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
  list(tables = list(expr = datExpr, traits = datTraits), packages = "WGCNA")
}
