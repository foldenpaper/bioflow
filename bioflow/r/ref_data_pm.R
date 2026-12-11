# Reference data for bioflow verify-official, loaded unchanged: glmnet's CoxExample (1000 x 30, time / status;
# columns named V1..V30), survival's pbc (randomised patients, status 2 = death -> 1, as in timeROC's help
# example) and survival's lung (complete age / sex, status 2 = death -> 1).
main <- function(inp, params) {
  if (params$which == "cox") {
    suppressPackageStartupMessages(library(glmnet))
    data(CoxExample, package = "glmnet", envir = environment())
    x <- CoxExample$x; colnames(x) <- paste0("V", seq_len(ncol(x))); rownames(x) <- paste0("S", seq_len(nrow(x)))
    y <- CoxExample$y
    return(list(tables = list(x = as.data.frame(x),
                              obs = data.frame(time = y[, "time"], event = y[, "status"], row.names = rownames(x))),
                packages = "glmnet"))
  }
  suppressPackageStartupMessages(library(survival))
  if (params$which == "pbc") {
    d <- survival::pbc; d <- d[!is.na(d$trt), ]
    d$status <- as.numeric(d$status == 2)
    obs <- data.frame(time = d$time, event = d$status, bili = d$bili, row.names = paste0("P", d$id))
  } else if (params$which == "lungx") {   # lung with its numeric clinical variables as features (NA kept)
    d <- survival::lung
    obs <- data.frame(time = d$time, event = as.numeric(d$status == 2), sex = d$sex,
                      row.names = paste0("L", seq_len(nrow(d))))
    x <- d[, c("age", "ph.karno", "wt.loss", "meal.cal")]; rownames(x) <- rownames(obs)
    return(list(tables = list(x = x, obs = obs), packages = "survival"))
  } else {
    d <- survival::lung; d <- d[!is.na(d$age) & !is.na(d$sex), ]
    obs <- data.frame(time = d$time, event = as.numeric(d$status == 2), age = d$age, sex = d$sex,
                      row.names = paste0("L", seq_len(nrow(d))))
  }
  list(tables = list(x = data.frame(dummy = rep(0, nrow(obs)), row.names = rownames(obs)), obs = obs),
       packages = "survival")
}
