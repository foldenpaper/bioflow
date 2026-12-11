# BayesPrism (Chu et al., Nature Cancer 2022) with the authors' R package (github Danko-Lab/BayesPrism), as its
# deconvolution tutorial runs it: [cleanup.genes -> select.gene.type] -> new.prism (cell types, optional cell
# states and malignant key) -> run.prism (initial Gibbs, then the updated-reference Gibbs) -> get.fraction.
main <- function(inp, params) {
  suppressWarnings(suppressPackageStartupMessages(library(BayesPrism)))
  ref <- Matrix::t(inp$ref)                      # cells x genes (count.matrix) or cell types x genes (GEP)
  mix <- t(as.matrix(inp$mix))                   # samples x genes
  labels <- as.character(inp$labels)
  states <- if (length(inp$states)) as.character(inp$states) else NULL
  key <- if (length(params$key) && nzchar(params$key)) params$key else NULL
  sink(tempfile())                               # BayesPrism prints progress tables
  on.exit(sink(), add = TRUE)
  if (isTRUE(params$cleanup)) {                  # the tutorial's gene clean-up of the single-cell reference
    ref <- cleanup.genes(input = ref, input.type = params$input_type, species = params$species,
                         gene.group = unlist(params$gene_groups), exp.cells = params$exp_cells)
    if (length(params$gene_type)) ref <- select.gene.type(ref, gene.type = unlist(params$gene_type))
  }
  ref <- as.matrix(ref)                          # new.prism takes a dense matrix (kept sparse until the clean-up)
  pr <- new.prism(reference = ref, input.type = params$input_type, cell.type.labels = labels,
                  cell.state.labels = states, key = key, mixture = mix,
                  outlier.cut = params$outlier_cut, outlier.fraction = params$outlier_fraction,
                  pseudo.min = params$pseudo_min)
  gc <- list(chain.length = params$chain_length, burn.in = params$burn_in, thinning = params$thinning,
             n.cores = params$n_cpus, seed = params$seed, alpha = params$alpha)
  bp <- run.prism(pr, n.cores = params$n_cpus, update.gibbs = isTRUE(params$update_reference), gibbs.control = gc)
  th0 <- get.fraction(bp = bp, which.theta = "first", state.or.type = "type")
  th <- if (isTRUE(params$update_reference)) get.fraction(bp = bp, which.theta = "final", state.or.type = "type") else th0
  cv <- if (isTRUE(params$update_reference)) bp@posterior.theta_f@theta.cv else th0 * NA  # the initial stage reports no CV
  dimnames(cv) <- dimnames(th)
  out <- list(theta_initial = as.data.frame(th0), theta = as.data.frame(th), theta_cv = as.data.frame(cv))
  cts <- colnames(th0)
  for (k in seq_along(cts)) out[[paste0("Z_", k)]] <- as.data.frame(get.exp(bp = bp, state.or.type = "type",
                                                                             cell.name = cts[k]))
  list(tables = out, values = list(cell_types = cts, n_genes = ncol(ref)), packages = "BayesPrism")
}
