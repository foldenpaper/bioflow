#!/usr/bin/env Rscript
# ==============================================================================
# BioFlow 官方 Monocle 2 双分支命运热图通用模块
#   - 计算层完全调用官方 monocle::plot_genes_branched_heatmap
#     （VGAM 负二项样条平滑、行 Z-score 与 Ward.D2 层次聚类）
#   - 导出标准化 plot_data CSV（供 bioflow.plots.branched_fate_heatmap 重绘）
#   - 可选直接经 ComplexHeatmap + cairo_pdf 按 BioFlow style.json 输出原生矢量 PDF
# ==============================================================================

DEFAULT_SEED <- 0L
DEFAULT_BRANCH_POINT <- 1L
DEFAULT_NUM_CLUSTERS <- 3L
DEFAULT_Z_LIM <- 2.5
DEFAULT_WIDTH_IN <- 492.0 / 72.0
DEFAULT_HEIGHT_IN <- 210.0 / 72.0
DEFAULT_RASTER_QUALITY <- 5L

# 加载 BioFlow style.json 配色与排版参数（零硬编码十六进制色值）
load_style_bundle <- function(style_path) {
  st <- jsonlite::fromJSON(style_path, simplifyVector = TRUE)
  list(
    diverging = as.character(unlist(st$palettes$diverging)),
    col_root = as.character(st$palettes$regulation$Up),
    col_left = as.character(st$palettes$categorical[7L]),
    col_right = as.character(st$palettes$categorical[4L]),
    col_border = as.character(st$palettes$grid_border),
    col_ref = as.character(st$lines$reference_line_color),
    font_family = as.character(st$fonts$family[1L]),
    base_pt = as.numeric(st$fonts$size_pt$base),
    axis_lw = as.numeric(st$lines$axis_width_pt)
  )
}

# 兼容 igraph >= 2.1.0（已将内部辅助函数 nei() 更名为 .nei()），不改变 monocle 算法逻辑
patch_monocle_igraph_nei <- function() {
  replace_sym <- function(expr) {
    if (is.symbol(expr) && identical(as.character(expr), "nei")) {
      return(as.name(".nei"))
    }
    if (is.call(expr) || is.pairlist(expr)) {
      for (i in seq_along(expr)) {
        if (!is.null(expr[[i]])) {
          expr[[i]] <- replace_sym(expr[[i]])
        }
      }
    }
    expr
  }
  fn <- utils::getFromNamespace("buildBranchCellDataSet", "monocle")
  body(fn) <- replace_sym(body(fn))
  utils::assignInNamespace("buildBranchCellDataSet", fn, ns = "monocle")
}

# 将官方聚类簇按中轴/左支/右支平均 Z-score 一一映射至语义分支标签
assign_cluster_roles <- function(norm_mat, cl_vec, mid_col, role_names) {
  n_col <- ncol(norm_mat)
  cl_ids <- sort(unique(as.character(cl_vec)))
  c_left <- seq_len(max(1L, floor(n_col * 0.25)))
  c_mid <- seq(max(1L, mid_col - 14L), min(n_col, mid_col + 15L))
  c_right <- seq(min(n_col, ceiling(n_col * 0.75)), n_col)

  if (length(cl_ids) != 3L || length(role_names) != 3L) {
    return(stats::setNames(paste0("Cluster ", cl_ids), cl_ids))
  }

  score_mat <- matrix(0, nrow = 3L, ncol = 3L, dimnames = list(cl_ids, role_names))
  for (cid in cl_ids) {
    sub_m <- norm_mat[cl_vec == cid, , drop = FALSE]
    score_mat[cid, 1L] <- mean(sub_m[, c_mid, drop = FALSE], na.rm = TRUE)
    score_mat[cid, 2L] <- mean(sub_m[, c_left, drop = FALSE], na.rm = TRUE)
    score_mat[cid, 3L] <- mean(sub_m[, c_right, drop = FALSE], na.rm = TRUE)
  }

  perms <- list(
    c(1L, 2L, 3L), c(1L, 3L, 2L),
    c(2L, 1L, 3L), c(2L, 3L, 1L),
    c(3L, 1L, 2L), c(3L, 2L, 1L)
  )
  best_score <- -Inf
  best_perm <- perms[[1L]]
  for (pm in perms) {
    sc <- score_mat[1L, pm[1L]] + score_mat[2L, pm[2L]] + score_mat[3L, pm[3L]]
    if (sc > best_score) {
      best_score <- sc
      best_perm <- pm
    }
  }
  stats::setNames(role_names[best_perm], cl_ids)
}

# 调用官方 monocle::plot_genes_branched_heatmap 计算双分支平滑矩阵与官方聚类结果
compute_monocle_branched_matrix <- function(
    cds,
    genes,
    branch_point = DEFAULT_BRANCH_POINT,
    num_clusters = DEFAULT_NUM_CLUSTERS,
    branch_labels = c("Fate 1", "Fate 2"),
    pre_label = "Pre-branch",
    right_probe_genes = character(0),
    cores = 1L,
    seed = DEFAULT_SEED
) {
  set.seed(as.integer(seed))
  patch_monocle_igraph_nei()

  sel_genes <- intersect(unique(as.character(genes)), rownames(cds))
  if (length(sel_genes) < max(3L, as.integer(num_clusters))) {
    stop("有效分支基因数量不足，无法构建双分支命运热图。")
  }

  # 在空设备中运行官方函数以获取完整平滑矩阵与层次聚类对象
  grDevices::pdf(NULL)
  on.exit(if (grDevices::dev.cur() > 1L) grDevices::dev.off(), add = TRUE)
  ph_res <- suppressWarnings(
    monocle::plot_genes_branched_heatmap(
      cds[sel_genes, ],
      branch_point = as.integer(branch_point),
      num_clusters = as.integer(num_clusters),
      cores = as.integer(cores),
      branch_labels = as.character(branch_labels),
      use_gene_short_name = TRUE,
      show_rownames = FALSE,
      return_heatmap = TRUE
    )
  )

  norm_mat <- if (!is.null(ph_res$heatmap_matrix)) ph_res$heatmap_matrix else ph_res$norm_mat
  tree_row <- if (!is.null(ph_res$ph_res$tree_row)) ph_res$ph_res$tree_row else ph_res$ph$tree_row
  n_col <- ncol(norm_mat)
  mid_col <- if (!is.null(ph_res$col_gap_ind)) as.integer(ph_res$col_gap_ind) else as.integer(floor(n_col / 2))

  # 如提供右支锚定探针基因，则自动校正直觉左右方向
  probe_hit <- intersect(as.character(right_probe_genes), rownames(norm_mat))
  if (length(probe_hit) > 0L) {
    mean_left <- mean(norm_mat[probe_hit, seq_len(floor(n_col * 0.25)), drop = FALSE], na.rm = TRUE)
    mean_right <- mean(norm_mat[probe_hit, seq(ceiling(n_col * 0.75), n_col), drop = FALSE], na.rm = TRUE)
    if (is.finite(mean_left) && is.finite(mean_right) && mean_left > mean_right) {
      norm_mat <- norm_mat[, rev(seq_len(n_col)), drop = FALSE]
      mid_col <- n_col - mid_col + 1L
    }
  }

  if (!is.null(tree_row$order)) {
    norm_mat <- norm_mat[tree_row$order, , drop = FALSE]
  }
  cl_raw <- as.character(ph_res$annotation_row[rownames(norm_mat), "Cluster"])
  role_levels <- c(pre_label, branch_labels[1L], branch_labels[2L])
  role_map <- assign_cluster_roles(norm_mat, cl_raw, mid_col, role_levels)
  mapped <- unname(role_map[cl_raw])
  lvl <- if (length(unique(cl_raw)) == 3L) role_levels else unique(mapped)
  row_split <- factor(mapped, levels = lvl)

  ord_idx <- order(row_split)
  list(
    matrix = norm_mat[ord_idx, , drop = FALSE],
    cluster = row_split[ord_idx],
    mid_col = mid_col,
    left_label = branch_labels[1L],
    pre_label = pre_label,
    right_label = branch_labels[2L]
  )
}

# 将双分支平滑矩阵导出为 BioFlow plot_data 标准 CSV（供 bioflow.plots.branched_fate_heatmap 重绘）
export_branched_plot_data <- function(res, out_csv) {
  dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
  mat <- as.matrix(res$matrix)
  colnames(mat) <- sprintf("pt_%03d", seq_len(ncol(mat)))
  df <- data.frame(
    gene = rownames(mat),
    cluster = as.character(res$cluster),
    mat,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  utils::write.csv(df, out_csv, row.names = FALSE)
  invisible(out_csv)
}

# 使用 ComplexHeatmap + cairo_pdf 按 BioFlow style.json 输出出版级原生矢量 PDF
render_branched_heatmap_pdf <- function(
    res,
    out_pdf,
    style_json,
    left_label = res$left_label,
    pre_label = res$pre_label,
    right_label = res$right_label,
    row_titles = NULL,
    mark_genes = character(0),
    z_lim = DEFAULT_Z_LIM,
    width_in = DEFAULT_WIDTH_IN,
    height_in = DEFAULT_HEIGHT_IN,
    raster_quality = DEFAULT_RASTER_QUALITY
) {
  if (.Platform$OS.type == "windows") {
    grDevices::windowsFonts(Arial = grDevices::windowsFont("Arial"))
  }
  dir.create(dirname(out_pdf), recursive = TRUE, showWarnings = FALSE)
  sb <- load_style_bundle(style_json)

  norm_mat <- res$matrix
  row_split <- res$cluster
  n_col <- ncol(norm_mat)
  mid_col <- res$mid_col

  col_fun <- circlize::colorRamp2(seq(-z_lim, z_lim, length.out = length(sb$diverging)), sb$diverging)
  fate_cols <- stats::setNames(c(sb$col_left, sb$col_root, sb$col_right), c(left_label, pre_label, right_label))
  lvls <- levels(row_split)
  row_cols <- stats::setNames(
    rep(c(sb$col_root, sb$col_left, sb$col_right), length.out = length(lvls)),
    lvls
  )

  half_span <- max(6L, as.integer(round(n_col * 0.05)))
  col_zone <- rep(right_label, n_col)
  col_zone[seq_len(max(1L, mid_col - half_span))] <- left_label
  col_zone[seq(max(1L, mid_col - half_span + 1L), min(n_col, mid_col + half_span))] <- pre_label

  top_ha <- ComplexHeatmap::HeatmapAnnotation(
    BranchHeader = ComplexHeatmap::anno_empty(height = grid::unit(4.4, "mm"), border = FALSE),
    Trajectory = col_zone,
    col = list(Trajectory = fate_cols),
    simple_anno_size = grid::unit(2.3, "mm"),
    show_annotation_name = FALSE,
    show_legend = FALSE,
    gap = grid::unit(0.8, "mm")
  )

  left_ha <- ComplexHeatmap::rowAnnotation(
    Module = as.character(row_split),
    col = list(Module = row_cols),
    simple_anno_size = grid::unit(2.0, "mm"),
    show_annotation_name = FALSE,
    show_legend = FALSE
  )

  mark_present <- intersect(as.character(mark_genes), rownames(norm_mat))
  right_ha <- if (length(mark_present) > 0L) {
    ComplexHeatmap::rowAnnotation(
      Genes = ComplexHeatmap::anno_mark(
        at = match(mark_present, rownames(norm_mat)),
        labels = mark_present,
        which = "row",
        side = "right",
        labels_gp = grid::gpar(fontfamily = sb$font_family, fontsize = sb$base_pt, fontface = "plain"),
        link_width = grid::unit(3.6, "mm"),
        link_gp = grid::gpar(lwd = 0.5),
        padding = grid::unit(0.55, "mm")
      )
    )
  } else {
    NULL
  }

  r_titles <- if (is.null(row_titles)) lvls else as.character(row_titles)
  ht <- ComplexHeatmap::Heatmap(
    norm_mat,
    name = "Row Z-score",
    col = col_fun,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_row_names = FALSE,
    show_column_names = FALSE,
    row_split = row_split,
    row_title = r_titles,
    row_title_rot = 0,
    row_title_gp = grid::gpar(fontfamily = sb$font_family, fontsize = sb$base_pt, fontface = "plain"),
    row_gap = grid::unit(1.3, "mm"),
    border = FALSE,
    top_annotation = top_ha,
    left_annotation = left_ha,
    right_annotation = right_ha,
    use_raster = TRUE,
    raster_device = "agg_png",
    raster_quality = as.integer(raster_quality),
    heatmap_legend_param = list(
      title = "Row Z-score",
      at = c(-2, 0, 2),
      labels = c("-2", "0", "2"),
      title_gp = grid::gpar(fontfamily = sb$font_family, fontsize = sb$base_pt, fontface = "plain"),
      labels_gp = grid::gpar(fontfamily = sb$font_family, fontsize = sb$base_pt, fontface = "plain"),
      legend_height = grid::unit(24, "mm"),
      grid_width = grid::unit(2.6, "mm")
    )
  )

  grDevices::cairo_pdf(out_pdf, width = width_in, height = height_in, family = sb$font_family, bg = "white")
  on.exit(grDevices::dev.off(), add = TRUE)
  ComplexHeatmap::draw(
    ht,
    heatmap_legend_side = "right",
    padding = grid::unit(c(1.5, 2.0, 1.5, 1.5), "mm")
  )

  ComplexHeatmap::decorate_annotation("BranchHeader", {
    grid::grid.text(
      paste0("\u2190 ", left_label),
      x = grid::unit(0.01, "npc"),
      y = grid::unit(0.45, "npc"),
      just = "left",
      gp = grid::gpar(fontfamily = sb$font_family, fontsize = sb$base_pt, fontface = "plain")
    )
    grid::grid.text(
      pre_label,
      x = grid::unit(0.50, "npc"),
      y = grid::unit(0.45, "npc"),
      just = "center",
      gp = grid::gpar(fontfamily = sb$font_family, fontsize = sb$base_pt, fontface = "plain")
    )
    grid::grid.text(
      paste0(right_label, " \u2192"),
      x = grid::unit(0.99, "npc"),
      y = grid::unit(0.45, "npc"),
      just = "right",
      gp = grid::gpar(fontfamily = sb$font_family, fontsize = sb$base_pt, fontface = "plain")
    )
  })

  mid_frac <- mid_col / n_col
  for (s_i in seq_len(length(lvls))) {
    ComplexHeatmap::decorate_heatmap_body("Row Z-score", row_slice = s_i, {
      grid::grid.lines(
        x = grid::unit(c(mid_frac, mid_frac), "npc"),
        y = grid::unit(c(0, 1), "npc"),
        gp = grid::gpar(col = sb$col_border, lwd = 0.8, lty = "dashed")
      )
    })
  }
  invisible(out_pdf)
}

# 解析命令行键值对参数（--key value）
parse_cli_args <- function(argv) {
  out <- list()
  i <- 1L
  while (i <= length(argv)) {
    key <- argv[[i]]
    if (startsWith(key, "--") && i < length(argv)) {
      out[[substring(key, 3L)]] <- argv[[i + 1L]]
      i <- i + 2L
    } else {
      i <- i + 1L
    }
  }
  out
}

# 命令行入口：从 Monocle 2 CellDataSet .rds 计算双分支热图并导出 CSV 与矢量 PDF
run_cli <- function(argv) {
  opt <- parse_cli_args(argv)
  if (is.null(opt$cds) || is.null(opt$genes)) {
    stop("命令行调用需提供 --cds <monocle2_cds.rds> 与 --genes <逗号分隔基因或单列文本文件>。")
  }
  suppressPackageStartupMessages({
    library(Matrix)
    library(Biobase)
    library(monocle)
    library(jsonlite)
  })
  cds <- readRDS(opt$cds)
  genes <- if (file.exists(opt$genes)) {
    trimws(readLines(opt$genes, warn = FALSE))
  } else {
    trimws(unlist(strsplit(opt$genes, ",", fixed = TRUE)))
  }
  genes <- genes[nzchar(genes)]

  left_label <- if (!is.null(opt[["left-label"]])) opt[["left-label"]] else "Fate 1"
  pre_label <- if (!is.null(opt[["pre-label"]])) opt[["pre-label"]] else "Pre-branch"
  right_label <- if (!is.null(opt[["right-label"]])) opt[["right-label"]] else "Fate 2"
  branch_point <- if (!is.null(opt[["branch-point"]])) as.integer(opt[["branch-point"]]) else DEFAULT_BRANCH_POINT
  num_clusters <- if (!is.null(opt[["num-clusters"]])) as.integer(opt[["num-clusters"]]) else DEFAULT_NUM_CLUSTERS
  right_probes <- if (!is.null(opt[["right-probes"]])) trimws(unlist(strsplit(opt[["right-probes"]], ",", fixed = TRUE))) else character(0)
  mark_genes <- if (!is.null(opt[["mark-genes"]])) trimws(unlist(strsplit(opt[["mark-genes"]], ",", fixed = TRUE))) else character(0)

  res <- compute_monocle_branched_matrix(
    cds = cds,
    genes = genes,
    branch_point = branch_point,
    num_clusters = num_clusters,
    branch_labels = c(left_label, right_label),
    pre_label = pre_label,
    right_probe_genes = right_probes
  )
  if (!is.null(opt[["out-csv"]])) {
    export_branched_plot_data(res, opt[["out-csv"]])
  }
  if (!is.null(opt[["out-pdf"]])) {
    if (is.null(opt[["style-json"]])) {
      stop("导出矢量 PDF 需通过 --style-json 指定 BioFlow style.json 路径。")
    }
    suppressPackageStartupMessages({
      library(ComplexHeatmap)
      library(circlize)
      library(grid)
      library(ragg)
    })
    render_branched_heatmap_pdf(
      res = res,
      out_pdf = opt[["out-pdf"]],
      style_json = opt[["style-json"]],
      left_label = left_label,
      pre_label = pre_label,
      right_label = right_label,
      mark_genes = mark_genes
    )
  }
}

if (sys.nframe() == 0L && length(commandArgs(trailingOnly = TRUE)) > 0L) {
  run_cli(commandArgs(trailingOnly = TRUE))
}
