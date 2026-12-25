# Kaplan-Meier, Cox and its checks with survival + survminer. Sources: vignette("survival"), vignette("Informative_Survival_Plots", package = "survminer"),
# ?ggforest, ?ggcoxzph, ?surv_cutpoint ; time-dependent ROC: ?timeROC
suppressPackageStartupMessages({ library(survival); library(survminer) })
P <- list(data = "clinical.csv", out = "results/survival", time = "time", event = "event",
          group = NULL,            # a categorical column, or a continuous one with cut = "median"
          cut = "median",          # "optimal" uses surv_cutpoint(): its p value is optimistic, never report it as confirmation
          cox = character(0),      # columns of the multivariable model
          roc = NULL, roc_times = NULL)
P <- modifyList(P, if (length(a <- commandArgs(TRUE))) jsonlite::fromJSON(a[1]) else list())  # Rscript x.R params.json
if (!l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_ALL", "C.UTF-8"))   # a server in the C locale garbles ·, − and Greek letters in figures
dir.create(file.path(P$out, "figures"), recursive = TRUE, showWarnings = FALSE)
fig <- function(name, draw, w = 7, h = 5) for (dev in c("pdf", "png")) {   # only saves; the drawing is the package's own
  f <- file.path(P$out, "figures", paste0(name, ".", dev))
  if (dev == "pdf") pdf(f, w, h) else png(f, w, h, units = "in", res = 200)
  x <- draw(); if (inherits(x, c("ggplot", "patchwork", "Heatmap", "HeatmapList"))) print(x); dev.off()
}
d <- read.csv(P$data); d <- d[!is.na(d[[P$time]]) & !is.na(d[[P$event]]), ]; d$time_ <- d[[P$time]]; d$event_ <- as.integer(d[[P$event]])
if (!all(d$event_ %in% 0:1)) stop("event must be 0 = censored, 1 = event")
if (!is.null(P$group)) {
  g <- d[[P$group]]
  if (is.numeric(g) && length(unique(g)) > 4) {
    if (P$cut == "optimal") { sc <- surv_cutpoint(d, time = "time_", event = "event_", variables = P$group); print(summary(sc)); fig("00_cutpoint", \() print(plot(sc, P$group, palette = "npg")[[1]]), 6, 6)
      g <- surv_categorize(sc)[[P$group]] } else g <- ifelse(g > median(g, na.rm = TRUE), "high", "low") }
  d$group_ <- factor(g); fit <- survfit(Surv(time_, event_) ~ group_, data = d); print(fit)
  fig("01_km", \() print(ggsurvplot(fit, data = d, pval = TRUE, conf.int = TRUE, risk.table = TRUE, risk.table.y.text.col = TRUE, surv.median.line = "hv",
        legend.labs = levels(d$group_), legend.title = P$group), newpage = FALSE), 8, 7) }
if (length(P$cox)) {
  cox <- coxph(reformulate(P$cox, "Surv(time_, event_)"), data = d); print(summary(cox))
  write.csv(data.frame(summary(cox)$conf.int, p = summary(cox)$coefficients[, "Pr(>|z|)"], check.names = FALSE), file.path(P$out, "cox.csv"))
  fig("02_forest", \() ggforest(cox, data = d), 9, 1.5 + 0.6 * length(coef(cox)))
  z <- cox.zph(cox); print(z)                                                     # p < 0.05: proportional hazards does not hold
  fig("03_ph_check", \() print(ggcoxzph(z)), 9, 8) }
if (!is.null(P$roc)) {
  library(timeROC); k <- !is.na(d[[P$roc]])
  roc <- timeROC(T = d$time_[k], delta = d$event_[k], marker = d[[P$roc]][k], cause = 1, weighting = "marginal", times = P$roc_times, iid = TRUE); print(roc)
  fig("04_timeROC", \() { cols <- seq_along(P$roc_times) + 1; for (i in seq_along(P$roc_times)) plot(roc, time = P$roc_times[i], col = cols[i], add = i > 1, title = FALSE)
        legend("bottomright", sprintf("t = %s, AUC = %.2f", P$roc_times, roc$AUC), col = cols, lwd = 2, bty = "n") }, 6, 6) }
