# NetBID2 (Dong et al., Nat Commun 2023) driver activity with the authors' R package (github jyyulab/NetBID):
# cal.Activity() on a target_list laid out as get.SJAracne.network() returns it (per driver: target, MI, spearman).
main <- function(inp, params) {
  suppressPackageStartupMessages(library(NetBID2))
  net <- inp$net
  tl <- lapply(split(net, net$driver), function(d) {
    df <- data.frame(target = d$target, MI = d$MI, spearman = d$spearman, stringsAsFactors = FALSE)
    rownames(df) <- df$target
    df
  })
  cal <- t(as.matrix(inp$expr))                 # genes x samples, as NetBID2 expects
  ac <- cal.Activity(target_list = tl, cal_mat = cal, es.method = params$es_method, std = isTRUE(params$std))
  if (isFALSE(ac)) stop("NetBID2 cal.Activity refused the input (see its message above)")
  list(tables = list(activity = as.data.frame(t(as.matrix(ac)))), values = list(), packages = "NetBID2")
}
