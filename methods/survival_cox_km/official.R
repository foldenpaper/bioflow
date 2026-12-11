# Kaplan-Meier (survfit), log-rank (survdiff), Cox PH (coxph) and the Grambsch-Therneau PH test (cox.zph)
# with Therneau's R package survival, BH with stats::p.adjust. Python builds the predictors (continuous ones
# scaled to 1 SD); every statistic is computed here.
main <- function(inp, params) {
  suppressPackageStartupMessages(library(survival))
  s <- inp$surv
  tt <- as.numeric(s$time); ee <- as.integer(s$event)
  out <- list(); vals <- list()
  if (!is.null(inp$tests)) {
    X <- inp$tests
    C <- if (!is.null(inp$covariates)) inp$covariates else NULL
    rows <- list()
    for (j in colnames(X)) {
      x <- as.numeric(X[[j]]); ok <- !is.na(x)
      d <- data.frame(time = tt[ok], event = ee[ok], x = x[ok])
      if (!is.null(C)) d <- cbind(d, C[ok, , drop = FALSE])
      fit <- tryCatch(coxph(Surv(time, event) ~ ., data = d, ties = params$ties), error = function(e) NULL)
      if (is.null(fit) || is.na(coef(fit)[["x"]])) next
      cf <- summary(fit)$coefficients["x", ]
      ci <- exp(confint(fit)["x", ])
      ph <- tryCatch(cox.zph(fit, transform = "km")$table["x", "p"], error = function(e) NA_real_)
      rows[[j]] <- data.frame(log_hr = cf[["coef"]], hr = cf[["exp(coef)"]], se = cf[["se(coef)"]],
                              ci_low = ci[[1]], ci_high = ci[[2]], z = cf[["z"]], pvalue = cf[["Pr(>|z|)"]],
                              ph_pvalue = ph, row.names = j)
    }
    out$cox <- if (length(rows)) do.call(rbind, rows) else data.frame()
    if (nrow(out$cox)) out$cox$padj <- stats::p.adjust(out$cox$pvalue, method = "BH")
  }
  if (!is.null(s$group)) {
    g <- factor(as.character(s$group))
    sd <- survdiff(Surv(tt, ee) ~ g)
    vals$logrank_pvalue <- sd$pvalue
    km <- survfit(Surv(tt, ee) ~ g, conf.type = "log-log")
    grp <- rep(sub("^g=", "", names(km$strata)), km$strata)
    first <- data.frame(group = levels(g), time = 0, survival = 1, ci_low = 1, ci_high = 1,
                        n_at_risk = as.integer(table(g)[levels(g)]), n_events = 0L)
    curve <- data.frame(group = grp, time = km$time, survival = km$surv, ci_low = km$lower, ci_high = km$upper,
                        n_at_risk = km$n.risk, n_events = km$n.event)
    out$km <- rbind(first, curve)
  }
  list(tables = out, values = vals, packages = "survival")
}
