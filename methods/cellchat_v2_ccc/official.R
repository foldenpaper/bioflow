# CellChat v2 (Jin, Plikus & Nie, Nat Protoc 2024): communication probability, pathways, networks and roles,
# computed by the authors' package. One object per split group (condition), compared with CellChat's own
# liftCellChat / mergeCellChat / compareInteractions. Native figures are CellChat's own netVisual_* and
# netAnalysis_* functions; colours come from the project's palette_lock (passed in) and style.json.
main <- function(inp, params) {
  suppressPackageStartupMessages({ library(CellChat); library(Matrix) })
  X <- Matrix::t(inp$X)                                   # genes x cells, log-normalized
  labels <- as.character(inp$labels)
  cells <- colnames(X)
  split <- if (is.null(inp$split)) rep("all", length(cells)) else as.character(inp$split)
  db <- if (identical(params$organism, "human")) CellChatDB.human else CellChatDB.mouse
  db_use <- if (is.null(params$db_search)) subsetDB(db) else
    subsetDB(db, search = params$db_search, key = "annotation")

  run_one <- function(idx) {
    meta <- data.frame(labels = labels[idx], row.names = cells[idx])
    cc <- createCellChat(object = X[, idx, drop = FALSE], meta = meta, group.by = "labels")
    cc@DB <- db_use
    cc <- subsetData(cc)
    cc <- identifyOverExpressedGenes(cc)
    cc <- identifyOverExpressedInteractions(cc)
    set.seed(params$seed)
    cc <- computeCommunProb(cc, type = params$type, trim = params$trim,
                            population.size = isTRUE(params$population_size),
                            nboot = params$nboot, seed.use = params$seed)
    cc <- filterCommunication(cc, min.cells = params$min_cells)
    cc <- computeCommunProbPathway(cc)
    cc <- aggregateNet(cc)
    netAnalysis_computeCentrality(cc, slot.name = "netP")
  }

  groups <- unique(split)
  objs <- lapply(groups, function(g) run_one(which(split == g)))
  names(objs) <- groups

  long_net <- function(m, what, g) {
    d <- as.data.frame(as.table(m), stringsAsFactors = FALSE)
    names(d) <- c("source", "target", "value")
    d$measure <- what
    d$group <- g
    d
  }
  lr <- list(); pw <- list(); net <- list(); roles <- list()
  for (g in groups) {
    cc <- objs[[g]]
    a <- subsetCommunication(cc)
    if (nrow(a)) { a$group <- g; lr[[g]] <- a }
    b <- subsetCommunication(cc, slot.name = "netP")
    if (nrow(b)) { b$group <- g; pw[[g]] <- b }
    net[[g]] <- rbind(long_net(cc@net$count, "count", g), long_net(cc@net$weight, "weight", g))
    centr <- cc@netP$centr
    for (path in names(centr)) {
      for (k in intersect(c("outdeg", "indeg", "flowbet", "info"), names(centr[[path]]))) {
        v <- centr[[path]][[k]]
        roles[[length(roles) + 1]] <- data.frame(group = g, pathway = path, cell_group = names(v),
                                                 measure = k, value = as.numeric(v))
      }
    }
    if (!is.null(params$rds_dir)) saveRDS(cc, file.path(params$rds_dir, paste0(make.names(g), ".rds")))
  }
  bind <- function(x) if (length(x)) do.call(rbind, x) else data.frame()
  tables <- list(lr = bind(lr), pathways = bind(pw), network = bind(net), roles = bind(roles))
  for (nm in names(tables)) if (nrow(tables[[nm]])) rownames(tables[[nm]]) <- NULL

  figures <- character(0); figure_errors <- character(0)
  if (!is.null(params$figure_dir)) {
    st <- jsonlite::fromJSON(params$style_json, simplifyVector = TRUE)
    family <- as.character(st$fonts$family[1L])
    div <- unlist(st$palettes$diverging)
    col_use <- unlist(params$colors)
    draw_pdf <- function(file, w, h, expr) {
      path <- file.path(params$figure_dir, file)
      grDevices::cairo_pdf(path, width = w, height = h, family = family, bg = "white")
      ok <- tryCatch({ force(expr); TRUE },
                     error = function(e) { figure_errors[[file]] <<- conditionMessage(e); FALSE },
                     finally = grDevices::dev.off())
      if (ok) figures <<- c(figures, path) else unlink(path)
    }
    for (g in groups) {
      cc <- objs[[g]]
      cu <- col_use[levels(cc@idents)]
      size <- as.numeric(table(cc@idents))
      tag <- make.names(g)
      draw_pdf(paste0("cellchat_circle_count_", tag, ".pdf"), 5, 5,
               netVisual_circle(cc@net$count, vertex.weight = size, weight.scale = TRUE, label.edge = FALSE,
                                color.use = cu, title.name = paste("Number of interactions", g)))
      draw_pdf(paste0("cellchat_circle_weight_", tag, ".pdf"), 5, 5,
               netVisual_circle(cc@net$weight, vertex.weight = size, weight.scale = TRUE, label.edge = FALSE,
                                color.use = cu, title.name = paste("Interaction strength", g)))
      draw_pdf(paste0("cellchat_roles_", tag, ".pdf"), 9, 6, {
        h1 <- netAnalysis_signalingRole_heatmap(cc, pattern = "outgoing", color.use = cu)
        h2 <- netAnalysis_signalingRole_heatmap(cc, pattern = "incoming", color.use = cu)
        ComplexHeatmap::draw(h1 + h2)
      })
      draw_pdf(paste0("cellchat_bubble_", tag, ".pdf"), 9, 7, print(netVisual_bubble(cc, remove.isolate = TRUE)))
    }
    if (length(groups) == 2) {
      lv <- union(levels(objs[[1]]@idents), levels(objs[[2]]@idents))
      lifted <- lapply(objs, liftCellChat, group.new = lv)
      merged <- mergeCellChat(lifted, add.names = groups)
      draw_pdf("cellchat_compare_interactions.pdf", 6, 3.5, {
        g1 <- compareInteractions(merged, show.legend = FALSE, group = c(1, 2))
        g2 <- compareInteractions(merged, show.legend = FALSE, group = c(1, 2), measure = "weight")
        print(patchwork::wrap_plots(g1, g2))
      })
      draw_pdf("cellchat_diff_interaction.pdf", 9, 4.5, {
        graphics::par(mfrow = c(1, 2), xpd = TRUE)
        netVisual_diffInteraction(merged, weight.scale = TRUE, color.edge = c(div[length(div)], div[1]))
        netVisual_diffInteraction(merged, weight.scale = TRUE, measure = "weight",
                                  color.edge = c(div[length(div)], div[1]))
      })
    }
  }

  list(tables = tables,
       values = list(groups = groups, organism = params$organism,
                     db_search = if (is.null(params$db_search)) "default (all but Non-protein Signaling)" else params$db_search,
                     n_lr = nrow(tables$lr), figures = figures, figure_errors = as.list(figure_errors)),
       packages = c("CellChat"))
}
