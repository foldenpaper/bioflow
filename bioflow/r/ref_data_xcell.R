# Reference data for bioflow verify-official: the xCell repository's vignette data (vignettes/sdy420.rds,
# ImmPort SDY420: Illumina array expression, log2, and CyTOF cell fractions), loaded unchanged.
main <- function(inp, params) {
  s <- readRDS(params$rds)
  list(tables = list(expr = as.data.frame(s$expr), fcs = as.data.frame(s$fcs)), packages = character(0))
}
