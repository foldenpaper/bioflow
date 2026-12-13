# Diagnostic gene selection for two groups with the packages' own calls: glmnet cv.glmnet (LASSO logistic),
# randomForest (importance), caret rfe with an SVM (SVM-RFE), then pROC roc / ci.auc (DeLong) per selected gene.
main <- function(inp, params) {
  x <- t(as.matrix(inp$expr))                       # samples x genes
  y <- factor(as.character(inp$samples$group), levels = c(params$reference, params$treated))
  parts <- unlist(params$parts)
  out <- list(); vals <- list()
  if ("lasso" %in% parts) {
    suppressPackageStartupMessages(library(glmnet))
    set.seed(params$seed)
    cvfit <- cv.glmnet(x, y, family = "binomial", alpha = params$alpha, nfolds = params$nfolds,
                       type.measure = params$type_measure)
    lam <- if (params$lambda == "lambda.1se") cvfit$lambda.1se else cvfit$lambda.min
    cf <- as.matrix(coef(cvfit, s = params$lambda))
    out$lasso <- data.frame(gene = rownames(cf)[-1], coef = cf[-1, 1])
    out$lasso_cv <- data.frame(lambda = cvfit$lambda, cvm = cvfit$cvm, cvup = cvfit$cvup, cvlo = cvfit$cvlo,
                               nzero = as.integer(cvfit$nzero))
    b <- as.matrix(cvfit$glmnet.fit$beta)
    out$lasso_path <- data.frame(gene = rep(rownames(b), ncol(b)), lambda = rep(cvfit$glmnet.fit$lambda, each = nrow(b)),
                                 coef = as.vector(b))
    vals$lambda <- lam; vals$lambda_min <- cvfit$lambda.min; vals$lambda_1se <- cvfit$lambda.1se
  }
  if ("rf" %in% parts) {
    suppressPackageStartupMessages(library(randomForest))
    set.seed(params$seed)
    rf <- randomForest(x, y, ntree = params$ntree, importance = TRUE)
    imp <- importance(rf)
    out$rf <- data.frame(gene = rownames(imp), MeanDecreaseAccuracy = imp[, "MeanDecreaseAccuracy"],
                         MeanDecreaseGini = imp[, "MeanDecreaseGini"])
    vals$rf_oob_error <- rf$err.rate[params$ntree, "OOB"]
  }
  if ("svm_rfe" %in% parts) {
    suppressPackageStartupMessages(library(caret))
    set.seed(params$seed)
    sizes <- unlist(params$rfe_sizes); sizes <- sizes[sizes > 0 & sizes < ncol(x)]
    if (!length(sizes)) sizes <- 1L
    ctrl <- rfeControl(functions = caretFuncs, method = "cv", number = params$nfolds)
    fit <- rfe(as.data.frame(x), y, sizes = sizes, rfeControl = ctrl, method = "svmRadial")
    out$svm_rfe <- data.frame(gene = predictors(fit))
    out$svm_rfe_curve <- data.frame(variables = fit$results$Variables, accuracy = fit$results$Accuracy)
  }
  if ("roc" %in% parts && length(unlist(params$roc_genes))) {
    suppressPackageStartupMessages(library(pROC))
    rows <- list(); curves <- list()
    for (g in unlist(params$roc_genes)) {
      r <- roc(y, x[, g], levels = c(params$reference, params$treated), quiet = TRUE)
      ci <- ci.auc(r)
      rows[[g]] <- data.frame(gene = g, auc = as.numeric(auc(r)), ci_low = ci[1], ci_high = ci[3],
                              direction = r$direction)
      curves[[g]] <- data.frame(gene = g, specificity = r$specificities, sensitivity = r$sensitivities)
    }
    out$roc <- do.call(rbind, rows)
    out$roc_curves <- do.call(rbind, curves)
  }
  used <- c(lasso = "glmnet", rf = "randomForest", svm_rfe = "caret", roc = "pROC")[intersect(parts, c("lasso", "rf", "svm_rfe", "roc"))]
  list(tables = out, values = vals, packages = unname(used))
}
