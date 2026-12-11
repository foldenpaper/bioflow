# Toy data with planted modules for bioflow: the WGCNA tutorial "Simulated-01-dataSimulation" as written
# (simulateDatExpr5Modules, 50 samples, 3000 genes, seed 1): true module labels and the binary trait y, which
# the green module tracks (+0.6) and the brown module opposes (-0.6).
main <- function(inp, params) {
  suppressPackageStartupMessages(library(WGCNA))
  no.obs <- 50
  ESturquoise <- 0; ESbrown <- -.6; ESgreen <- .6; ESyellow <- 0
  nGenes1 <- 3000
  simulateProportions1 <- c(0.2, 0.15, 0.08, 0.06, 0.04)
  set.seed(1)
  MEgreen <- rnorm(no.obs)
  scaledy <- MEgreen * ESgreen + sqrt(1 - ESgreen^2) * rnorm(no.obs)
  y <- ifelse(scaledy > median(scaledy), 2, 1)
  MEturquoise <- ESturquoise * scaledy + sqrt(1 - ESturquoise^2) * rnorm(no.obs)
  MEblue <- .6 * MEturquoise + sqrt(1 - .6^2) * rnorm(no.obs)
  MEbrown <- ESbrown * scaledy + sqrt(1 - ESbrown^2) * rnorm(no.obs)
  MEyellow <- ESyellow * scaledy + sqrt(1 - ESyellow^2) * rnorm(no.obs)
  dat1 <- simulateDatExpr5Modules(MEturquoise = MEturquoise, MEblue = MEblue, MEbrown = MEbrown,
                                  MEyellow = MEyellow, MEgreen = MEgreen, nGenes = nGenes1,
                                  simulateProportions = simulateProportions1)
  datExpr <- data.frame(dat1$datExpr)
  dimnames(datExpr) <- list(paste("Sample", seq_len(nrow(datExpr)), sep = ""),
                            paste("Gene", seq_len(ncol(datExpr)), sep = ""))
  list(tables = list(expr = datExpr, truth = data.frame(module = dat1$truemodule, row.names = colnames(datExpr)),
                     y = data.frame(y = y, row.names = rownames(datExpr))),
       packages = "WGCNA")
}
