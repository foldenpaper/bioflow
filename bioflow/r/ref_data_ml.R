# Reference data for bioflow verify-official: glmnet's BinomialExample (100 x 30, binary y) and pROC's aSAH
# (113 patients, outcome Good/Poor, s100b and ndka), loaded unchanged; glmnet's x gets column names V1..V30.
main <- function(inp, params) {
  if (params$which == "binomial") {
    suppressPackageStartupMessages(library(glmnet))
    data(BinomialExample, package = "glmnet", envir = environment())
    x <- BinomialExample$x; colnames(x) <- paste0("V", seq_len(ncol(x)))
    rownames(x) <- paste0("S", seq_len(nrow(x)))
    return(list(tables = list(x = as.data.frame(x), y = data.frame(y = as.character(BinomialExample$y),
                                                                   row.names = rownames(x))),
                packages = "glmnet"))
  }
  suppressPackageStartupMessages(library(pROC))
  data(aSAH, package = "pROC", envir = environment())
  rownames(aSAH) <- paste0("P", seq_len(nrow(aSAH)))
  list(tables = list(x = aSAH[, c("s100b", "ndka")], y = data.frame(y = as.character(aSAH$outcome),
                                                                     row.names = rownames(aSAH))),
       packages = "pROC")
}
