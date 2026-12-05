# BioFlow R runner: called by bioflow.methods.run() for a card with `language: r`.
#   Rscript --vanilla r_runner.R <card run.R> <work dir>
# The work dir holds what Python wrote: X.mtx (cells/samples x genes, Matrix Market), obs.csv, var.csv,
# params.json. The card's run.R defines
#   run(X, obs, var, params)   # X: dgCMatrix with rownames = obs names, colnames = var names
# and returns a list with any of
#   tables = list(<name> = data.frame, ...)   -> results/tables/[<dataset>/]<name>.csv
#   obs    = data.frame (rownames = obs names)  -> new or changed obs columns
#   uns    = list(...)                          -> adata.uns[<card id>]
# Needs the R packages Matrix and jsonlite.
suppressPackageStartupMessages({
  library(Matrix)
  library(jsonlite)
})
args <- commandArgs(trailingOnly = TRUE)
card_r <- args[[1]]
work <- args[[2]]

X <- as(readMM(file.path(work, "X.mtx")), "CsparseMatrix")
obs <- read.csv(file.path(work, "obs.csv"), row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
var <- read.csv(file.path(work, "var.csv"), row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
rownames(X) <- rownames(obs)
colnames(X) <- rownames(var)
params <- fromJSON(file.path(work, "params.json"), simplifyVector = TRUE)
if (length(params) == 0) params <- list()

env <- new.env()
sys.source(card_r, envir = env)
if (!exists("run", envir = env, inherits = FALSE)) stop("run.R must define run(X, obs, var, params)")
res <- env$run(X, obs, var, params)
if (is.null(res)) res <- list()

out <- file.path(work, "out")
dir.create(file.path(out, "tables"), recursive = TRUE, showWarnings = FALSE)
for (nm in names(res$tables)) {
  write.csv(res$tables[[nm]], file.path(out, "tables", paste0(nm, ".csv")), row.names = FALSE)
}
if (!is.null(res$obs)) write.csv(res$obs, file.path(out, "obs.csv"))
if (!is.null(res$uns)) writeLines(toJSON(res$uns, auto_unbox = TRUE, digits = NA, null = "null"),
                                  file.path(out, "uns.json"))
cat(paste0("R ", R.version$major, ".", R.version$minor, "\n"), file = file.path(out, "r_version.txt"))
