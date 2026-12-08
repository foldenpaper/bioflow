# Left-censored imputation with imputeLCMD::impute.MinProb (Lazar et al., J Proteome Res 2016):
# per sample, draws from N(q-quantile of the sample, median feature sd x tune.sigma).
main <- function(inp, params) {
  suppressPackageStartupMessages(library(imputeLCMD))
  X <- as.matrix(inp$X)                               # features x samples, log2, NA = missing
  set.seed(params$seed)
  out <- utils::capture.output(Y <- impute.MinProb(X, q = params$q, tune.sigma = params$tune_sigma))
  list(tables = list(imputed = as.data.frame(Y)), packages = "imputeLCMD")
}
