# Reference data for bioflow verify-official: diff_exp_example1 from the STRINGdb package (the vignette's example:
# a human DE table with pvalue, logFC, gene), unchanged.
main <- function(inp, params) {
  e <- new.env()
  data("diff_exp_example1", package = "STRINGdb", envir = e)
  list(tables = list(de = e$diff_exp_example1), packages = "STRINGdb")
}
