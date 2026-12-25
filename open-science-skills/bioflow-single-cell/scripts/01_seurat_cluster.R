# Seurat guided clustering, chunk by chunk as in the official tutorial, plus Harmony when samples need integrating.
# Tutorial: https://satijalab.org/seurat/articles/pbmc3k_tutorial   (read: github.com/satijalab/seurat vignettes/pbmc3k_tutorial.Rmd)
# Harmony:  vignette("Seurat", package = "harmony")
# Every figure is a Seurat / harmony function; nothing is drawn by hand.
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(patchwork); library(ggplot2) })
P <- list(
  input = "filtered_feature_bc_matrix", # 10x folder, or an .rds holding a Seurat object (raw counts)
  out = "results/seurat", project = "sc",
  mt_pattern = "^MT-",                  # mouse: "^mt-"
  min_features = 200, max_features = 2500, max_mt = 5,  # the tutorial's PBMC values: look at 01_qc first, then set yours
  nfeatures = 2000, dims = 10, resolution = 0.5,        # dims: read it off 05_elbow
  batch = NULL,                         # metadata column to integrate with Harmony, e.g. "sample"
  features = NULL,                      # marker genes for FeaturePlot / VlnPlot
  seed = 42)
P <- modifyList(P, if (length(a <- commandArgs(TRUE))) jsonlite::fromJSON(a[1]) else list())  # Rscript x.R params.json
if (!l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_ALL", "C.UTF-8"))   # a server in the C locale garbles ·, − and Greek letters in figures
dir.create(file.path(P$out, "figures"), recursive = TRUE, showWarnings = FALSE)
fig <- function(name, draw, w = 7, h = 5) for (dev in c("pdf", "png")) {   # only saves; the drawing is the package's own
  f <- file.path(P$out, "figures", paste0(name, ".", dev))
  if (dev == "pdf") pdf(f, w, h) else png(f, w, h, units = "in", res = 200)
  x <- draw(); if (inherits(x, c("ggplot", "patchwork", "Heatmap", "HeatmapList"))) print(x); dev.off()
}

obj <- if (grepl("\\.rds$", P$input)) readRDS(P$input) else
  CreateSeuratObject(counts = Read10X(data.dir = P$input), project = P$project, min.cells = 3, min.features = 200)

## QC and selecting cells
obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = P$mt_pattern)
if (all(obj$percent.mt == 0)) warning("no gene matches ", P$mt_pattern, ": the mitochondrial filter does nothing")
fig("01_qc_violin", \() VlnPlot(obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3), 13, 7)
fig("02_qc_scatter", \() FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "percent.mt") +
      FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA"), 13, 6)
n0 <- ncol(obj)
keep <- obj$nFeature_RNA > P$min_features & obj$nFeature_RNA < P$max_features & obj$percent.mt < P$max_mt
obj <- obj[, keep]
message(sprintf("cells kept: %d of %d (%.1f%% removed)", ncol(obj), n0, 100 * (1 - ncol(obj) / n0)))

## Normalize, variable features, scale, PCA
obj <- NormalizeData(obj)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = P$nfeatures)
fig("03_variable_features", \() LabelPoints(plot = VariableFeaturePlot(obj), points = head(VariableFeatures(obj), 10), repel = TRUE), 8, 5)
obj <- ScaleData(obj)
obj <- RunPCA(obj, features = VariableFeatures(obj), seed.use = P$seed, verbose = FALSE)
fig("04_pca_loadings", \() VizDimLoadings(obj, dims = 1:2, reduction = "pca"), 10, 6)
fig("04_pca_heatmap", \() DimHeatmap(obj, dims = 1:9, cells = min(500, ncol(obj)), balanced = TRUE, fast = FALSE), 9, 12)
fig("05_elbow", \() ElbowPlot(obj), 7, 5)

## Integration (only when asked for)
red <- "pca"
if (!is.null(P$batch)) {
  suppressPackageStartupMessages(library(harmony))
  set.seed(P$seed)
  obj <- RunHarmony(obj, P$batch)
  red <- "harmony"
  obj <- RunUMAP(obj, reduction = "pca", dims = 1:P$dims, reduction.name = "umap.unintegrated", seed.use = P$seed, verbose = FALSE)
}

## Cluster and UMAP
obj <- FindNeighbors(obj, reduction = red, dims = 1:P$dims)
obj <- FindClusters(obj, resolution = P$resolution, random.seed = P$seed)
obj <- RunUMAP(obj, reduction = red, dims = 1:P$dims, seed.use = P$seed, verbose = FALSE)
fig("06_umap_clusters", \() DimPlot(obj, reduction = "umap", label = TRUE), 7, 6)
if (!is.null(P$batch)) fig("06_umap_before_after", \()
  (DimPlot(obj, reduction = "umap.unintegrated", group.by = P$batch) + ggtitle("before Harmony")) +
  (DimPlot(obj, reduction = "umap", group.by = P$batch) + ggtitle("after Harmony")), 13, 6)

## Cluster markers (labels only: they describe the clusters, they are not a condition test)
if (length(Layers(obj, search = "data")) > 1) obj <- JoinLayers(obj)
markers <- FindAllMarkers(obj, only.pos = TRUE)
write.csv(markers, file.path(P$out, "cluster_markers.csv"), row.names = FALSE)
top10 <- markers %>% group_by(cluster) %>% dplyr::filter(avg_log2FC > 1) %>% slice_head(n = 10) %>% ungroup()
obj <- ScaleData(obj, features = union(VariableFeatures(obj), top10$gene), verbose = FALSE)
fig("07_marker_heatmap", \() DoHeatmap(obj, features = top10$gene) + NoLegend(), 12, 12)
top3 <- markers %>% group_by(cluster) %>% slice_head(n = 3) %>% ungroup()
fig("08_marker_dotplot", \() DotPlot(obj, features = unique(top3$gene)) + RotatedAxis(), 13, 5)
if (length(P$features)) {
  fig("09_feature_umap", \() FeaturePlot(obj, features = P$features), 12, 10)
  fig("09_feature_violin", \() VlnPlot(obj, features = P$features), 14, 10)
}
saveRDS(obj, file.path(P$out, "seurat_clustered.rds"))
writeLines(capture.output(sessionInfo()), file.path(P$out, "sessionInfo_01.txt"))
