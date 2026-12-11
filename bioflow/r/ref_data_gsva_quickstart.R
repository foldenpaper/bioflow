# Reference data for bioflow verify-official: the GSVA vignette's quick start (Haenzelmann et al. 2013):
# 10000 genes x 30 samples of N(0,1) (set.seed(123)), three sets g1-3, g4-6, g7-10; set1 raised by 2 in
# samples 16-30.
main <- function(inp, params) {
  p <- 10000; n <- 30; nGrp1 <- 15; nGrp2 <- n - nGrp1
  geneSets <- list(set1 = paste("g", 1:3, sep = ""), set2 = paste("g", 4:6, sep = ""),
                   set3 = paste("g", 7:10, sep = ""))
  set.seed(123)
  y <- matrix(rnorm(n * p), nrow = p, ncol = n,
              dimnames = list(paste("g", 1:p, sep = ""), paste("s", 1:n, sep = "")))
  y[geneSets$set1, (nGrp1 + 1):n] <- y[geneSets$set1, (nGrp1 + 1):n] + 2
  list(tables = list(values = as.data.frame(t(y)),
                     samples = data.frame(row.names = colnames(y), condition = rep(c("A", "B"), c(nGrp1, nGrp2))),
                     sets = data.frame(set = rep(names(geneSets), lengths(geneSets)), gene = unlist(geneSets))),
       packages = "GSVA")
}
