# Protein-protein interaction network and hub genes with the authors' packages: STRINGdb (Szklarczyk et al. 2023;
# the STRINGdb vignette: STRINGdb$new, map, get_interactions) and igraph (Csardi & Nepusz 2006: degree, betweenness,
# closeness, eigen_centrality, components). cytoHubba's MCC has no R package and is not computed.
main <- function(inp, params) {
  suppressPackageStartupMessages({ library(STRINGdb); library(igraph) })
  sdb <- STRINGdb::STRINGdb(version = params$string_version, species = as.integer(params$taxon),
                      score_threshold = as.integer(params$score_threshold), network_type = params$network_type,
                      input_directory = params$cache_dir)
  df <- data.frame(gene = as.character(inp$genes$gene), stringsAsFactors = FALSE)
  mapped <- sdb$map(df, "gene", removeUnmappedRows = TRUE)
  inter <- sdb$get_interactions(mapped$STRING_id)
  first <- !duplicated(mapped$STRING_id)
  id2g <- setNames(mapped$gene[first], mapped$STRING_id[first])
  e <- unique(data.frame(from = id2g[inter$from], to = id2g[inter$to], combined_score = inter$combined_score,
                         stringsAsFactors = FALSE))
  g <- igraph::graph_from_data_frame(e, directed = FALSE, vertices = data.frame(name = unique(id2g)))
  g <- igraph::simplify(g, remove.multiple = TRUE, remove.loops = TRUE, edge.attr.comb = list(combined_score = "max"))
  comp <- igraph::components(g)
  nodes <- data.frame(row.names = igraph::V(g)$name,
                      degree = igraph::degree(g),
                      betweenness = igraph::betweenness(g, weights = NA),
                      closeness = igraph::closeness(g, weights = NA),
                      eigen_centrality = igraph::eigen_centrality(g, weights = NA)$vector,
                      component = comp$membership)
  edges <- igraph::as_data_frame(g, what = "edges")
  list(tables = list(nodes = nodes, edges = edges),
       values = list(n_input = nrow(df), n_mapped = length(unique(mapped$STRING_id)),
                     n_edges = igraph::ecount(g), n_components = comp$no),
       packages = c("STRINGdb", "igraph"))
}
