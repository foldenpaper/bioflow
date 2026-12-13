# Over-representation with clusterProfiler (Yu et al. 2012; Wu et al. 2021): one-sided hypergeometric test per
# set; background = the tested features passed as `universe`. Parts (card.yaml):
#   sets     clusterProfiler::enricher on the sets the plan names (MSigDB, KEGG/SMPDB for metabolites, a GMT)
#   go       clusterProfiler::enrichGO on the organism's OrgDb (keyType SYMBOL), then clusterProfiler::simplify
#            (semantic redundancy, GOSemSim Wang measure) as in the clusterProfiler book
#   reactome ReactomePA::enrichPathway on Entrez ids mapped with clusterProfiler::bitr (Yu & He 2016)
main <- function(inp, params) {
  suppressPackageStartupMessages(library(clusterProfiler))
  universe <- as.character(unlist(inp$universe))
  part <- if (is.null(params$part)) "sets" else params$part
  orgdb <- NULL
  if (part %in% c("go", "reactome")) {
    suppressPackageStartupMessages(library(params$orgdb, character.only = TRUE))
    orgdb <- get(params$orgdb)
  }
  if (part == "reactome") {  # ReactomePA works on Entrez ids
    suppressPackageStartupMessages(library(ReactomePA))
    map <- suppressMessages(suppressWarnings(bitr(universe, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = orgdb)))
    map <- map[!duplicated(map$SYMBOL), ]
    to_entrez <- setNames(map$ENTREZID, map$SYMBOL)
  }
  t2g <- if (part == "sets") data.frame(term = as.character(inp$net$source), gene = as.character(inp$net$target))
  max_size <- if (is.null(params$max_size)) 1e6 else params$max_size
  out <- list()
  for (dir in names(inp$hits)) {
    hits <- as.character(unlist(inp$hits[[dir]]))
    if (!length(hits)) next
    e <- if (part == "sets") {
      enricher(hits, universe = universe, TERM2GENE = t2g, minGSSize = params$min_size, maxGSSize = max_size,
               pvalueCutoff = 1, qvalueCutoff = 1, pAdjustMethod = "BH")
    } else if (part == "go") {
      # simplify() compares every pair of terms it is given, so (as in the book) only terms passing the
      # cut-off are kept; with thousands of GO terms at cut-off 1 it would not finish
      ego <- enrichGO(hits, OrgDb = orgdb, keyType = "SYMBOL", ont = params$go_ont, universe = universe,
                      minGSSize = params$min_size, maxGSSize = max_size, pAdjustMethod = "BH",
                      pvalueCutoff = params$go_cutoff, qvalueCutoff = 1)
      if (!is.null(ego) && nrow(as.data.frame(ego)) > 1 && !is.null(params$simplify_cutoff))
        ego <- clusterProfiler::simplify(ego, cutoff = params$simplify_cutoff, by = "p.adjust", select_fun = min)
      ego
    } else {
      g <- unname(to_entrez[hits[hits %in% names(to_entrez)]])
      if (!length(g)) next
      ReactomePA::enrichPathway(g, organism = params$reactome_organism, universe = unname(to_entrez),
                                minGSSize = params$min_size, maxGSSize = max_size, pAdjustMethod = "BH",
                                pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE)
    }
    if (is.null(e)) next
    r <- as.data.frame(e)
    # clusterProfiler >= 4.20 / DOSE >= 4.6 lists Count-0 sets at cutoff 1; drop them and redo BH over hit sets
    # (never on part == "go", where go_cutoff < 1 and simplify() already filtered the tested terms).
    if (part != "go" && "Count" %in% names(r) && any(r$Count == 0)) {
      r <- r[r$Count > 0, , drop = FALSE]
      if (nrow(r)) r$p.adjust <- stats::p.adjust(r$pvalue, method = "BH")
    }
    if (!nrow(r)) next
    r$direction <- dir
    out[[dir]] <- r
  }
  res <- if (length(out)) do.call(rbind, out) else data.frame()
  rownames(res) <- NULL
  list(tables = list(ora = res), packages = c("clusterProfiler", if (part == "reactome") "ReactomePA",
                                              if (!is.null(orgdb)) params$orgdb))
}
