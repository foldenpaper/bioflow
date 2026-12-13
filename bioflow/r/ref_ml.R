# Reference for bioflow verify-official, the packages' documented calls on their own example data:
# glmnet vignette "Logistic Regression" (cv.glmnet(x, y, family = "binomial", type.measure = "class"), seed added),
# randomForest's help example call (randomForest(x, y, importance = TRUE), seed added), and pROC's help example
# (roc(aSAH$outcome, aSAH$s100b); ci.auc, DeLong).
main <- function(inp, params) {
  if (params$which == "lasso") {
    suppressPackageStartupMessages(library(glmnet))
    data(BinomialExample, package = "glmnet", envir = environment())
    x <- BinomialExample$x; y <- BinomialExample$y; colnames(x) <- paste0("V", seq_len(ncol(x)))
    set.seed(params$seed)
    cvfit <- cv.glmnet(x, y, family = "binomial", type.measure = "class")
    cf <- as.matrix(coef(cvfit, s = "lambda.min"))
    return(list(tables = list(res = data.frame(coef = cf[-1, 1], row.names = rownames(cf)[-1])), packages = "glmnet"))
  }
  if (params$which == "rf") {
    suppressPackageStartupMessages(library(randomForest))
    data(BinomialExample, package = "glmnet", envir = environment())
    x <- BinomialExample$x; colnames(x) <- paste0("V", seq_len(ncol(x)))
    set.seed(params$seed)
    rf <- randomForest(x, factor(BinomialExample$y), importance = TRUE)
    imp <- importance(rf)
    return(list(tables = list(res = data.frame(MeanDecreaseGini = imp[, "MeanDecreaseGini"],
                                               MeanDecreaseAccuracy = imp[, "MeanDecreaseAccuracy"],
                                               row.names = rownames(imp))), packages = "randomForest"))
  }
  suppressPackageStartupMessages(library(pROC))
  data(aSAH, package = "pROC", envir = environment())
  rows <- lapply(c("s100b", "ndka"), function(g) {
    r <- roc(aSAH$outcome, aSAH[[g]], quiet = TRUE); ci <- ci.auc(r)
    data.frame(auc = as.numeric(auc(r)), ci_low = ci[1], ci_high = ci[3], row.names = g)
  })
  list(tables = list(res = do.call(rbind, rows)), packages = "pROC")
}
