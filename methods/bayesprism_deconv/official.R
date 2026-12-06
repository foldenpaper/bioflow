# BayesPrism (Chu et al., Nature Cancer 2022) with the authors' R package (github Danko-Lab/BayesPrism):
# new.prism -> run.prism (initial Gibbs, then the updated-reference Gibbs) -> get.fraction.
main <- function(inp, params) {
  suppressPackageStartupMessages(library(BayesPrism))
  ref <- as.matrix(inp$ref)                      # cells x genes (count.matrix) or cell types x genes (GEP)
  mix <- as.matrix(inp$mix)                      # samples x genes
  labels <- as.character(inp$labels)
  sink(tempfile())                               # BayesPrism prints progress tables
  on.exit(sink(), add = TRUE)
  pr <- new.prism(reference = ref, input.type = params$input_type, cell.type.labels = labels,
                  cell.state.labels = NULL, key = NULL, mixture = mix,
                  outlier.cut = params$outlier_cut, outlier.fraction = params$outlier_fraction,
                  pseudo.min = params$pseudo_min)
  gc <- list(chain.length = params$chain_length, burn.in = params$burn_in, thinning = params$thinning,
             n.cores = 1, seed = params$seed, alpha = params$alpha)
  bp <- run.prism(pr, n.cores = 1, update.gibbs = isTRUE(params$update_reference), gibbs.control = gc)
  th0 <- bp@posterior.initial.cellType
  th <- if (isTRUE(params$update_reference)) bp@posterior.theta_f else th0
  cv <- th@theta.cv
  if (!identical(dim(cv), dim(th@theta))) cv <- th@theta * NA   # the initial stage reports no CV
  dimnames(cv) <- dimnames(th@theta)
  out <- list(theta_initial = as.data.frame(th0@theta), theta = as.data.frame(th@theta),
              theta_cv = as.data.frame(cv))
  cts <- colnames(th0@theta)
  for (k in seq_along(cts)) out[[paste0("Z_", k)]] <- as.data.frame(th0@Z[, , cts[k]])
  list(tables = out, values = list(cell_types = cts), packages = "BayesPrism")
}
