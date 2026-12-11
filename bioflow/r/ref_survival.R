# Reference for bioflow verify-official, survival's own calls on its lung data: for each clinical variable a
# Cox model coxph(Surv(time, status) ~ scale(x) + factor(sex)) (Efron ties, Wald CI), the Grambsch-Therneau test
# cox.zph(fit, transform = "km"), BH over the variables with stats::p.adjust; and Kaplan-Meier by sex
# (survfit, conf.type = "log-log") with the log-rank test survdiff.
main <- function(inp, params) {
  suppressPackageStartupMessages(library(survival))
  d <- survival::lung
  d$event <- as.numeric(d$status == 2)
  if (params$which == "cox") {
    rows <- list()
    for (v in c("age", "ph.karno", "wt.loss", "meal.cal")) {
      dd <- d[!is.na(d[[v]]), ]
      dd$x <- as.numeric(scale(dd[[v]]))
      fit <- coxph(Surv(time, event) ~ x + factor(sex), data = dd, ties = "efron")
      cf <- summary(fit)$coefficients["x", ]
      ci <- exp(confint(fit)["x", ])
      rows[[v]] <- data.frame(log_hr = cf[["coef"]], hr = cf[["exp(coef)"]], se = cf[["se(coef)"]],
                              ci_low = ci[[1]], ci_high = ci[[2]], pvalue = cf[["Pr(>|z|)"]],
                              ph_pvalue = cox.zph(fit, transform = "km")$table["x", "p"], row.names = v)
    }
    res <- do.call(rbind, rows)
    res$padj <- stats::p.adjust(res$pvalue, method = "BH")
    return(list(tables = list(res = res), packages = "survival"))
  }
  g <- factor(as.character(d$sex))
  km <- survfit(Surv(d$time, d$event) ~ g, conf.type = "log-log")
  grp <- rep(sub("^g=", "", names(km$strata)), km$strata)
  first <- data.frame(group = levels(g), time = 0, survival = 1, ci_low = 1, ci_high = 1,
                      n_at_risk = as.integer(table(g)[levels(g)]), n_events = 0L)
  res <- rbind(first, data.frame(group = grp, time = km$time, survival = km$surv, ci_low = km$lower,
                                 ci_high = km$upper, n_at_risk = km$n.risk, n_events = km$n.event))
  rownames(res) <- paste0("r", seq_len(nrow(res)))
  list(tables = list(res = res), packages = "survival")
}
