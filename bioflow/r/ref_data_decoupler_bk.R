# Reference data for bioflow verify-official: decoupleR's bulk example (extdata/bk_data.rds, Badia-i-Mompel
# et al. 2022): limma top table of a knock-down experiment; the vignette ranks by the moderated t.
main <- function(inp, params) {
  data <- readRDS(file.path(system.file("extdata", package = "decoupleR"), "bk_data.rds"))
  tt <- as.data.frame(data$limma_ttop)
  list(tables = list(de = data.frame(gene = as.character(tt$ID), stat = as.numeric(tt$t))),
       packages = "decoupleR")
}
