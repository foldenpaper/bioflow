# Reference for bioflow verify-official: the STRINGdb vignette (STRINGdb$new (called as the generator), map, get_interactions) on the gene
# list the card used; node degree counted with base R from the unique gene pairs (no igraph).
main <- function(inp, params) {
  suppressPackageStartupMessages(library(STRINGdb))
  string_db <- STRINGdb::STRINGdb(version = params$version, species = as.integer(params$taxon),
                            score_threshold = as.integer(params$score_threshold), network_type = "full",
                            input_directory = path.expand(params$cache_dir))
  mapped <- string_db$map(data.frame(gene = inp$genes$gene), "gene", removeUnmappedRows = TRUE)
  inter <- string_db$get_interactions(mapped$STRING_id)
  first <- !duplicated(mapped$STRING_id)
  id2g <- setNames(mapped$gene[first], mapped$STRING_id[first])
  a <- id2g[inter$from]; b <- id2g[inter$to]
  keep <- a != b
  pairs <- unique(data.frame(x = pmin(a[keep], b[keep]), y = pmax(a[keep], b[keep])))
  deg <- table(factor(c(pairs$x, pairs$y), levels = unique(id2g)))
  list(tables = list(res = data.frame(row.names = names(deg), degree = as.integer(deg))), packages = "STRINGdb")
}
