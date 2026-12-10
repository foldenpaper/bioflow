# Reference data for bioflow verify-official: an example data set shipped with immunedeconv (Sturm et al. 2019),
# loaded unchanged from its .rda: expr_mat (genes x samples, TPM) and ref (flow-cytometry cell fractions).
main <- function(inp, params) {
  e <- new.env()
  load(params$rda, envir = e)
  d <- get(params$object, envir = e)
  ref <- as.data.frame(d$ref)
  list(tables = list(expr = as.data.frame(d$expr_mat), truth = ref), packages = character(0))
}
