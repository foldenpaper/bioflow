# CellChat v2, one object per condition, then the authors' comparison workflow.
# Tutorials: github.com/jinworks/CellChat tutorial/CellChat-vignette.Rmd and tutorial/Comparison_analysis_of_multiple_datasets.Rmd
# Install (authors' instructions): devtools::install_github("jinworks/CellChat")
# All figures are CellChat's own functions with its own colours.
suppressPackageStartupMessages({ library(Seurat); library(CellChat); library(patchwork); library(ComplexHeatmap) })
options(stringsAsFactors = FALSE)
P <- list(input = "results/seurat/seurat_annotated.rds", out = "results/cellchat", cell_type = "cell_type",
          condition = NULL, reference = NULL, treated = NULL,   # leave NULL for a single dataset
          organism = "human", db = NULL,  # db NULL = everything except Non-protein Signaling (the tutorial's advice); or "Secreted Signaling"
          type = "triMean", trim = 0.1,   # triMean is the default: fewer, stronger interactions; "truncatedMean" + trim finds weaker ones
          min_cells = 10, pathways = character(0), sources = NULL, targets = NULL, workers = 4, seed = 1)
P <- modifyList(P, if (length(a <- commandArgs(TRUE))) jsonlite::fromJSON(a[1]) else list())  # Rscript x.R params.json
if (!l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_ALL", "C.UTF-8"))   # a server in the C locale garbles ·, − and Greek letters in figures
dir.create(file.path(P$out, "figures"), recursive = TRUE, showWarnings = FALSE)
fig <- function(name, draw, w = 7, h = 5) for (dev in c("pdf", "png")) {   # only saves; the drawing is the package's own
  f <- file.path(P$out, "figures", paste0(name, ".", dev))
  if (dev == "pdf") pdf(f, w, h) else png(f, w, h, units = "in", res = 200)
  x <- draw(); if (inherits(x, c("ggplot", "patchwork", "Heatmap", "HeatmapList"))) print(x); dev.off()
}
obj <- readRDS(P$input); obj$labels <- droplevels(factor(obj[[]][[P$cell_type]]))
if (any(levels(obj$labels) == "0")) stop("CellChat does not accept a cell group called 0")
db <- if (P$organism == "human") CellChatDB.human else CellChatDB.mouse
db.use <- if (is.null(P$db)) subsetDB(db) else subsetDB(db, search = P$db, key = "annotation")
future::plan("multisession", workers = P$workers)

run_one <- function(o, name) {
  o$labels <- droplevels(o$labels)
  cc <- createCellChat(object = LayerData(o, assay = "RNA", layer = "data"), meta = data.frame(labels = o$labels, row.names = colnames(o)), group.by = "labels")
  cc@DB <- db.use
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = P$type, trim = if (P$type == "truncatedMean") P$trim, seed.use = P$seed)
  cc <- filterCommunication(cc, min.cells = P$min_cells)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cc <- netAnalysis_computeCentrality(cc, slot.name = "netP")
  write.csv(subsetCommunication(cc), file.path(P$out, paste0("lr_", name, ".csv")), row.names = FALSE)
  write.csv(subsetCommunication(cc, slot.name = "netP"), file.path(P$out, paste0("pathway_", name, ".csv")), row.names = FALSE)
  saveRDS(cc, file.path(P$out, paste0("cellchat_", name, ".rds")))
  size <- as.numeric(table(cc@idents))
  fig(paste0(name, "_circle"), \() { par(mfrow = c(1, 2), xpd = TRUE)
    netVisual_circle(cc@net$count, vertex.weight = size, weight.scale = TRUE, label.edge = FALSE, title.name = "Number of interactions")
    netVisual_circle(cc@net$weight, vertex.weight = size, weight.scale = TRUE, label.edge = FALSE, title.name = "Interaction weights/strength") }, 12, 6)
  fig(paste0(name, "_bubble"), \() netVisual_bubble(cc, sources.use = P$sources, targets.use = P$targets, remove.isolate = TRUE), 12, 10)
  fig(paste0(name, "_role_scatter"), \() netAnalysis_signalingRole_scatter(cc), 6, 5)
  fig(paste0(name, "_role_heatmap"), \() draw(netAnalysis_signalingRole_heatmap(cc, pattern = "outgoing") +
                                              netAnalysis_signalingRole_heatmap(cc, pattern = "incoming")), 11, 7)
  for (p in intersect(P$pathways, cc@netP$pathways)) {
    fig(paste(name, p, "circle", sep = "_"), \() netVisual_aggregate(cc, signaling = p, layout = "circle"), 6, 6)
    fig(paste(name, p, "chord", sep = "_"), \() netVisual_aggregate(cc, signaling = p, layout = "chord"), 7, 7)
    fig(paste(name, p, "contribution", sep = "_"), \() netAnalysis_contribution(cc, signaling = p), 5, 4)
    fig(paste(name, p, "expression", sep = "_"), \() plotGeneExpression(cc, signaling = p, enriched.only = TRUE, type = "violin"), 7, 7)
  }
  cc
}

if (is.null(P$condition)) invisible(run_one(obj, "all")) else {
  ids <- c(P$reference, P$treated); cond <- as.character(obj[[]][[P$condition]])
  object.list <- setNames(lapply(ids, \(g) run_one(obj[, cond == g], g)), ids)
  if (!identical(levels(object.list[[1]]@idents), levels(object.list[[2]]@idents))) {   # tutorial for different cell compositions
    lv <- union(levels(object.list[[1]]@idents), levels(object.list[[2]]@idents))
    object.list <- lapply(object.list, liftCellChat, group.new = lv)
  }
  cellchat <- mergeCellChat(object.list, add.names = names(object.list))
  fig("compare_interactions", \() compareInteractions(cellchat, show.legend = FALSE, group = c(1, 2)) +
        compareInteractions(cellchat, show.legend = FALSE, group = c(1, 2), measure = "weight"), 7, 4)
  fig("compare_diff_circle", \() { par(mfrow = c(1, 2), xpd = TRUE)          # red = higher in the second (treated) dataset
        netVisual_diffInteraction(cellchat, weight.scale = TRUE); netVisual_diffInteraction(cellchat, weight.scale = TRUE, measure = "weight") }, 12, 6)
  fig("compare_diff_heatmap", \() draw(netVisual_heatmap(cellchat) + netVisual_heatmap(cellchat, measure = "weight")), 12, 6)
  fig("compare_rankNet", \() rankNet(cellchat, mode = "comparison", measure = "weight", stacked = TRUE, do.stat = TRUE) +
        rankNet(cellchat, mode = "comparison", measure = "weight", stacked = FALSE, do.stat = TRUE), 11, 9)
  fig("compare_bubble", \() netVisual_bubble(cellchat, sources.use = P$sources, targets.use = P$targets, comparison = c(1, 2), angle.x = 45), 16, 11)
  for (pat in c("outgoing", "incoming")) {
    u <- union(object.list[[1]]@netP$pathways, object.list[[2]]@netP$pathways)
    fig(paste0("compare_role_", pat), \() draw(netAnalysis_signalingRole_heatmap(object.list[[1]], pattern = pat, signaling = u, title = ids[1], width = 6, height = 12) +
      netAnalysis_signalingRole_heatmap(object.list[[2]], pattern = pat, signaling = u, title = ids[2], width = 6, height = 12), ht_gap = unit(0.5, "cm")), 12, 9)
  }
  saveRDS(cellchat, file.path(P$out, "cellchat_merged.rds"))
}
writeLines(capture.output(sessionInfo()), file.path(P$out, "sessionInfo_05.txt"))
