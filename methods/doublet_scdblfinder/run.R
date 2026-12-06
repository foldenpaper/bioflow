# scDblFinder per-sample doublet calling via bioflow/r_runner.R (Germain et al., F1000Research 2022).
# Input X is cells x genes (dgCMatrix); SingleCellExperiment expects genes x cells.

run <- function(X, obs, var, params) {
  suppressPackageStartupMessages({
    library(SingleCellExperiment)
    library(scDblFinder)
  })

  sample_key <- if (!is.null(params$sample_key)) as.character(params$sample_key) else "sample"
  remove_dbl <- if (!is.null(params$remove)) isTRUE(params$remove) else TRUE
  seed <- if (!is.null(params$seed)) as.integer(params$seed) else 0L
  dbr <- params$dbr

  set.seed(seed)
  counts_gc <- Matrix::t(X)
  sce <- SingleCellExperiment(list(counts = counts_gc))

  use_samples <- NULL
  if (sample_key %in% colnames(obs)) {
    s_vec <- as.character(obs[[sample_key]])
    if (length(unique(s_vec)) > 1L) {
      use_samples <- s_vec
    }
  }

  args <- list(sce = sce, verbose = FALSE)
  if (!is.null(use_samples)) args$samples <- use_samples
  if (!is.null(dbr)) args$dbr <- as.numeric(dbr)

  sce <- do.call(scDblFinder, args)
  scores <- as.numeric(sce$scDblFinder.score)
  calls <- as.character(sce$scDblFinder.class) == "doublet"

  obs_out <- data.frame(
    doublet_score = scores,
    predicted_doublet = calls,
    row.names = rownames(obs),
     stringsAsFactors = FALSE
  )

  grp <- if (sample_key %in% colnames(obs)) as.character(obs[[sample_key]]) else rep("all", nrow(obs))
  sp_idx <- split(seq_len(nrow(obs)), grp)
  summary_df <- do.call(rbind, lapply(names(sp_idx), function(nm) {
    idx <- sp_idx[[nm]]
    n_tot <- length(idx)
    n_dbl <- sum(calls[idx])
    data.frame(
      sample = nm,
      n_cells = n_tot,
      n_doublets = n_dbl,
      pct_doublets = round(100.0 * n_dbl / max(n_tot, 1L), 2),
      stringsAsFactors = FALSE
    )
  }))

  uns_out <- list(
    n_before = nrow(obs),
    n_doublets = sum(calls),
    remove = remove_dbl
  )
  if (remove_dbl) {
    uns_out$`_keep_obs` <- rownames(obs)[!calls]
  }

  list(
    tables = list(doublet_summary = summary_df),
    obs = obs_out,
    uns = uns_out
  )
}
