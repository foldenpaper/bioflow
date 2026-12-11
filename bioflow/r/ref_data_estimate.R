# Reference data for bioflow verify-official: the example shipped with the estimate package (Yoshihara et al. 2013),
# extdata/sample_input.txt (10 ovarian cancer Affymetrix arrays, log2 expression, gene symbols x samples), unchanged.
main <- function(inp, params) {
  f <- system.file("extdata", "sample_input.txt", package = "estimate")
  x <- read.delim(f, row.names = 1, check.names = FALSE)
  list(tables = list(expr = x), packages = "estimate")
}
