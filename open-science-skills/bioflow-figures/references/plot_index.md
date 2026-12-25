# 想要的图 → 官方函数

“跑过”指 2026-12-25 用官方示例数据实际画出来并看过。

| 想要的图 | 官方函数 | 跑过 |
| --- | --- | --- |
| UMAP 按类型、按分组 | `Seurat::DimPlot`；`sc.pl.umap` | 是 |
| 基因在 UMAP 上 | `Seurat::FeaturePlot`；`sc.pl.umap(color=基因)` | 是 |
| marker 点图 | `Seurat::DotPlot`；`sc.pl.dotplot` | 是 |
| marker 热图 | `Seurat::DoHeatmap` | 是 |
| 小提琴 | `Seurat::VlnPlot`；`sc.pl.violin`、`sc.pl.stacked_violin` | 是 |
| 细胞比例堆叠图 | `speckle::plotCellTypeProps` | 是 |
| 火山图 | `EnhancedVolcano`；`limma::volcanoplot`；`dc.pl.volcano` | 是 |
| MA 图 | `DESeq2::plotMA`；`limma::plotMD` | 是 |
| 单个基因、每个样本一个点 | `DESeq2::plotCounts` | 是 |
| 样本 PCA / MDS | `DESeq2::plotPCA`；`limma::plotMDS` | 是 |
| 基因热图 | `pheatmap` | 是 |
| 复杂注释热图 | `ComplexHeatmap::Heatmap` | 否 |
| 韦恩图 | `limma::vennDiagram` | 是 |
| GSEA 曲线 | `fgsea::plotEnrichment`、`plotGseaTable` | 是 |
| GSEA 曲线（多条、带表） | `enrichplot::gseaplot2` | 否 |
| 富集点图、条形图、网络 | `enrichplot::dotplot`、`barplot`、`cnetplot`、`emapplot`、`ridgeplot` | 否 |
| 通讯圈图、弦图、气泡图、角色热图 | `CellChat::netVisual_circle`、`netVisual_aggregate`、`netVisual_bubble`、`netAnalysis_signalingRole_heatmap` | 否 |
| 两组通讯差异 | `CellChat::netVisual_diffInteraction`、`rankNet` | 否 |
| 拟时序基因曲线 | `tradeSeq::plotSmoothers`、`plotGeneCount` | 是 |
| PAGA | `sc.pl.paga` | 是 |
| TF / 通路活性 | `dc.pl.barplot` | 是 |
| KM 曲线带风险表 | `survminer::ggsurvplot` | 是 |
| Cox 森林图 | `survminer::ggforest` | 是 |
| 时间依赖 ROC | `plot(timeROC(...))` | 是 |
| WGCNA 树、模块性状热图 | `plotDendroAndColors`、`labeledHeatmap` | 是 |
| 空间图 | `Seurat::SpatialDimPlot`、`SpatialFeaturePlot`；`sq.pl.spatial_scatter` | 否 |
