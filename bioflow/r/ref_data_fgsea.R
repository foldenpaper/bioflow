# Reference data for bioflow verify-official: exampleRanks and examplePathways shipped with fgsea (its vignette).
main <- function(inp, params) {
  e <- new.env()
  data("examplePathways", "exampleRanks", package = "fgsea", envir = e)
  pw <- e$examplePathways
  list(tables = list(ranks = data.frame(stat = as.numeric(e$exampleRanks), row.names = names(e$exampleRanks)),
                     pathways = data.frame(pathway = rep(names(pw), lengths(pw)), gene = unlist(pw, use.names = FALSE))),
       packages = "fgsea")
}
