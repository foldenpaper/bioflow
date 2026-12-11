# Reference data for bioflow verify-official: Pickrell et al. 2010 (Nature) lymphoblastoid RNA-seq of 69 Yoruba
# individuals (tweeDEseqCountData::pickrell.eset; 40 female, 29 male), one sample per person: a population
# cohort large enough for a rank test.
main <- function(inp, params) {
  suppressPackageStartupMessages(library(Biobase))
  e <- new.env()
  data("pickrell", package = "tweeDEseqCountData", envir = e)
  es <- e$pickrell.eset
  list(tables = list(counts = as.data.frame(exprs(es)),
                     samples = data.frame(row.names = colnames(es), condition = as.character(pData(es)$gender))),
       packages = "tweeDEseqCountData")
}
