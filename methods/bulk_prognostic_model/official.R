# Prognostic gene signature with the packages' own calls: glmnet cv.glmnet (family "cox", LASSO), risk score from
# predict(type = "link"), survival survfit / survdiff / coxph for the high / low risk groups, timeROC (time-dependent
# AUC, marginal KM weights, iid = TRUE for the CI) and rms cph / nomogram / calibrate (nomogram and calibration).
main <- function(inp, params) {
  suppressPackageStartupMessages(library(survival))
  s <- inp$samples
  tt <- as.numeric(s$time); ee <- as.integer(s$event)
  parts <- unlist(params$parts)
  out <- list(); vals <- list(); used <- "survival"
  risk <- if (!is.null(s$risk_score)) as.numeric(s$risk_score) else NULL
  if ("lasso_cox" %in% parts) {
    suppressPackageStartupMessages(library(glmnet))
    x <- t(as.matrix(inp$expr))                      # samples x genes
    y <- Surv(tt, ee)
    set.seed(params$seed)
    cvfit <- cv.glmnet(x, y, family = "cox", alpha = params$alpha, nfolds = params$nfolds,
                       type.measure = params$type_measure)
    cf <- as.matrix(coef(cvfit, s = params$lambda))
    out$lasso <- data.frame(gene = rownames(cf), coef = cf[, 1])
    out$lasso_cv <- data.frame(lambda = cvfit$lambda, cvm = cvfit$cvm, cvup = cvfit$cvup, cvlo = cvfit$cvlo,
                               nzero = as.integer(cvfit$nzero))
    b <- as.matrix(cvfit$glmnet.fit$beta)
    out$lasso_path <- data.frame(gene = rep(rownames(b), ncol(b)),
                                 lambda = rep(cvfit$glmnet.fit$lambda, each = nrow(b)), coef = as.vector(b))
    risk <- as.numeric(predict(cvfit, newx = x, s = params$lambda, type = "link"))
    vals$lambda <- if (params$lambda == "lambda.1se") cvfit$lambda.1se else cvfit$lambda.min
    vals$lambda_min <- cvfit$lambda.min; vals$lambda_1se <- cvfit$lambda.1se
    used <- c(used, "glmnet")
  }
  if (is.null(risk)) stop("no risk score: turn on lasso_cox or give score_col")
  if (any(!is.finite(risk))) stop("risk score contains non-finite values")
  if (stats::sd(risk) == 0 && any(c("timeroc", "nomogram") %in% parts)) {
    stop("risk score is constant (LASSO-Cox selected 0 genes at ", params$lambda,
         "); try lambda_ = 'lambda.min' or check candidate genes")
  }
  cut <- if (is.null(params$cutoff)) stats::median(risk) else params$cutoff
  grp <- factor(ifelse(risk > cut, "High risk", "Low risk"), levels = c("Low risk", "High risk"))
  out$risk <- data.frame(sample = rownames(s), time = tt, event = ee, risk_score = risk,
                         risk_group = as.character(grp))
  vals$cutoff <- cut
  if (length(unique(grp)) == 2) {
    sd <- survdiff(Surv(tt, ee) ~ grp)
    vals$logrank_pvalue <- sd$pvalue
    fit <- coxph(Surv(tt, ee) ~ grp)
    ci <- exp(confint(fit))
    vals$hr_high <- unname(exp(coef(fit))); vals$hr_ci_low <- ci[1, 1]; vals$hr_ci_high <- ci[1, 2]
    km <- survfit(Surv(tt, ee) ~ grp, conf.type = "log-log")
    g <- rep(sub("^grp=", "", names(km$strata)), km$strata)
    first <- data.frame(group = levels(grp), time = 0, survival = 1, ci_low = 1, ci_high = 1,
                        n_at_risk = as.integer(table(grp)[levels(grp)]), n_events = 0L)
    out$km <- rbind(first, data.frame(group = g, time = km$time, survival = km$surv, ci_low = km$lower,
                                      ci_high = km$upper, n_at_risk = km$n.risk, n_events = km$n.event))
  }
  times <- unlist(params$times)
  if ("timeroc" %in% parts) {
    suppressPackageStartupMessages(library(timeROC))
    roc <- timeROC(T = tt, delta = ee, marker = risk, cause = 1, weighting = "marginal", times = times, iid = TRUE)
    ci <- confint(roc, level = 0.95)$CI_AUC / 100
    ci_low <- rep(NA_real_, length(times)); ci_high <- rep(NA_real_, length(times))
    ok_idx <- which(!is.na(roc$AUC))
    if (length(ok_idx) && !is.null(ci) && nrow(ci) == length(ok_idx)) {
      ci_low[ok_idx] <- ci[, 1]; ci_high[ok_idx] <- ci[, 2]
    }
    out$timeroc <- data.frame(time = times, auc = unname(roc$AUC), ci_low = ci_low, ci_high = ci_high)
    out$timeroc_curves <- do.call(rbind, lapply(seq_along(times), function(i)
      data.frame(time = times[i], fpr = roc$FP[, i], tpr = roc$TP[, i])))
    used <- c(used, "timeROC")
  }
  if ("nomogram" %in% parts) {
    suppressPackageStartupMessages(library(rms))
    d <- data.frame(time = tt, event = ee, risk_score = risk, check.names = FALSE)
    cov <- inp$covariates
    if (!is.null(cov)) d <- cbind(d, cov)
    dd <- datadist(d); options(datadist = dd); assign("dd", dd, envir = .GlobalEnv)
    bt <- function(v) ifelse(make.names(v) == v, v, paste0("`", gsub("`", "", v, fixed = TRUE), "`"))
    fml <- as.formula(paste("Surv(time, event) ~", paste(bt(setdiff(colnames(d), c("time", "event"))), collapse = " + ")))
    f <- cph(fml, data = d, x = TRUE, y = TRUE, surv = TRUE, time.inc = times[1])
    surv <- Survival(f)
    funs <- lapply(times, function(u) { force(u); function(lp) surv(u, lp) })
    nom <- nomogram(f, fun = funs, funlabel = paste0("S(", times, ")"),
                    fun.at = c(0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95))
    vars <- setdiff(names(nom), c("total.points", "lp", paste0("S(", times, ")")))
    vars <- vars[vapply(vars, function(v) is.list(nom[[v]]) && !is.null(nom[[v]]$points), logical(1))]
    out$nomogram_points <- do.call(rbind, lapply(vars, function(v)
      data.frame(variable = v, value = as.character(nom[[v]][[1]]), points = nom[[v]]$points)))
    fl <- Filter(function(k) !is.null(nom[[k]]) && length(nom[[k]]$x) > 0, paste0("S(", times, ")"))
    out$nomogram_total <- do.call(rbind, c(
      list(data.frame(axis = "Total points", points = nom$total.points$x, value = nom$total.points$x)),
      lapply(fl, function(k) data.frame(axis = k, points = nom[[k]]$x, value = nom[[k]]$x.real))))
    out$cph <- data.frame(term = names(coef(f)), coef = unname(coef(f)), hr = unname(exp(coef(f))))
    cind <- Hmisc::rcorr.cens(-predict(f), Surv(tt, ee))
    vals$c_index <- unname(cind["C Index"]); vals$c_index_se <- unname(cind["S.D."] / 2)
    cal <- list()
    for (u in times) {
      set.seed(params$seed)
      fu <- cph(fml, data = d, x = TRUE, y = TRUE, surv = TRUE, time.inc = u)
      cb <- calibrate(fu, cmethod = "KM", method = "boot", u = u, m = params$cal_m, B = params$cal_b)
      cal[[length(cal) + 1]] <- data.frame(time = u, predicted = cb[, "mean.predicted"], observed = cb[, "KM"],
                                           observed_corrected = cb[, "KM.corrected"], se = cb[, "std.err"])
    }
    out$calibration <- do.call(rbind, cal)
    used <- c(used, "rms")
  }
  list(tables = out, values = vals, packages = unique(used))
}
