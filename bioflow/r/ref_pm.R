# Reference for bioflow verify-official, the packages' documented calls on their own example data:
# glmnet vignette "Cox models" (cv.glmnet(x, y, family = "cox", type.measure = "C"), seed set), timeROC's help
# example on pbc (bilirubin, marginal weights, times = quantiles 0.2..0.8, iid = TRUE, confint), and rms cph /
# nomogram / calibrate (as in their help pages) on survival's lung with age and sex.
rn <- function(df) { rownames(df) <- paste0("r", seq_len(nrow(df))); df }
main <- function(inp, params) {
  suppressPackageStartupMessages(library(survival))
  if (params$which == "lasso") {
    suppressPackageStartupMessages(library(glmnet))
    data(CoxExample, package = "glmnet", envir = environment())
    x <- CoxExample$x; colnames(x) <- paste0("V", seq_len(ncol(x)))
    set.seed(params$seed)
    cvfit <- cv.glmnet(x, CoxExample$y, family = "cox", type.measure = "C")
    cf <- as.matrix(coef(cvfit, s = "lambda.min"))
    return(list(tables = list(res = data.frame(coef = cf[, 1], row.names = rownames(cf))), packages = "glmnet"))
  }
  if (params$which == "timeroc") {
    suppressPackageStartupMessages(library(timeROC))
    pbc <- survival::pbc; pbc <- pbc[!is.na(pbc$trt), ]
    pbc$status <- as.numeric(pbc$status == 2)
    roc <- timeROC(T = pbc$time, delta = pbc$status, marker = pbc$bili, cause = 1, weighting = "marginal",
                   times = quantile(pbc$time, probs = seq(0.2, 0.8, 0.1)), iid = TRUE)
    ci <- confint(roc, level = 0.95)$CI_AUC / 100
    return(list(tables = list(res = rn(data.frame(auc = unname(roc$AUC), ci_low = ci[, 1], ci_high = ci[, 2]))),
                packages = "timeROC"))
  }
  suppressPackageStartupMessages(library(rms))
  d <- survival::lung; d <- d[!is.na(d$age) & !is.na(d$sex), ]
  d <- data.frame(time = d$time, event = as.numeric(d$status == 2), age = d$age, sex = d$sex)
  dd <- datadist(d); options(datadist = dd); assign("dd", dd, envir = .GlobalEnv)
  times <- unlist(params$times)
  f <- cph(Surv(time, event) ~ age + sex, data = d, x = TRUE, y = TRUE, surv = TRUE, time.inc = times[1])
  surv <- Survival(f)
  funs <- lapply(times, function(u) { force(u); function(lp) surv(u, lp) })
  nom <- nomogram(f, fun = funs, funlabel = paste0("S(", times, ")"),
                  fun.at = c(0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95))
  if (params$what == "coef")
    return(list(tables = list(res = rn(data.frame(coef = unname(coef(f))))), packages = "rms"))
  if (params$what == "points")
    return(list(tables = list(res = rn(rbind(data.frame(points = nom$age$points),
                                             data.frame(points = nom$sex$points)))), packages = "rms"))
  cal <- list()
  for (u in times) {
    set.seed(params$seed)
    fu <- cph(Surv(time, event) ~ age + sex, data = d, x = TRUE, y = TRUE, surv = TRUE, time.inc = u)
    cb <- calibrate(fu, cmethod = "KM", method = "boot", u = u, m = params$cal_m, B = params$cal_b)
    cal[[length(cal) + 1]] <- data.frame(predicted = cb[, "mean.predicted"], observed_corrected = cb[, "KM.corrected"])
  }
  list(tables = list(res = rn(do.call(rbind, cal))), packages = "rms")
}
