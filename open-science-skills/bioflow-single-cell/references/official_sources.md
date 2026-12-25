# 单细胞：每一步的官方出处

2026-12-25 核对。“读到的版本”指实际打开并对照过的教程版本；R 教程随包安装，用 `vignette()` 可看到同一份。

| 步骤 | 官方教程 | 读到的版本 | 分析函数 | 出图函数 |
| --- | --- | --- | --- | --- |
| 空液滴 | DropletUtils vignette | 1.30.0 | `barcodeRanks` `emptyDrops` | 无，用教程里的 base R 代码 |
| 环境 RNA | decontX vignette | 1.8.0，celda 1.26.0 | `decontX` | `celda::plotDimReduceCluster` `plotDecontXContamination` `plotDecontXMarkerPercentage` |
| 双胞 | scDblFinder vignette | 1.24.10 | `scDblFinder` | 无，教程用 `hist()` |
| 质控、聚类、marker | [Seurat pbmc3k 教程](https://satijalab.org/seurat/articles/pbmc3k_tutorial) | Seurat 5.5.1，教程源码 2fee3a4 | `PercentageFeatureSet` `NormalizeData` `FindVariableFeatures` `ScaleData` `RunPCA` `FindNeighbors` `FindClusters` `RunUMAP` `FindAllMarkers` | `VlnPlot` `FeatureScatter` `VariableFeaturePlot` `LabelPoints` `VizDimLoadings` `DimHeatmap` `ElbowPlot` `DimPlot` `FeaturePlot` `DotPlot` `DoHeatmap` |
| 整合 | harmony vignette “Using harmony in Seurat” | 2.0.5 | `RunHarmony` | `DimPlot` |
| 注释 | 同 pbmc3k 教程 | 同上 | `RenameIdents` | `DotPlot` `DimPlot` |
| 组间差异 | [Seurat DE 教程](https://satijalab.org/seurat/articles/de_vignette)，DESeq2 vignette | 5.5.1，1.50.2 | `AggregateExpression` `DESeq` `results` | `DESeq2::plotPCA` `plotDispEsts` `plotMA` `plotCounts`，`EnhancedVolcano`，`VlnPlot` |
| 细胞比例 | speckle vignette | 1.10.0 | `propeller` `getTransformedProps` `propeller.ttest` | `plotCellTypeProps` `plotCellTypeMeanVar`，散点用教程里的 `stripchart` |
| 细胞通讯 | [CellChat-vignette](https://github.com/jinworks/CellChat/blob/main/tutorial/CellChat-vignette.Rmd)、Comparison_analysis_of_multiple_datasets | 2.2.0.9001，75253cd | `createCellChat` `subsetData` `identifyOverExpressedGenes` `identifyOverExpressedInteractions` `computeCommunProb` `filterCommunication` `computeCommunProbPathway` `aggregateNet` `netAnalysis_computeCentrality` `mergeCellChat` `liftCellChat` | `netVisual_circle` `netVisual_bubble` `netVisual_aggregate`（circle / chord / hierarchy） `netVisual_heatmap` `netAnalysis_contribution` `netAnalysis_signalingRole_scatter` `netAnalysis_signalingRole_heatmap` `plotGeneExpression` `compareInteractions` `netVisual_diffInteraction` `rankNet` |
| 轨迹 | slingshot vignette | 2.18.0 | `slingshot` `slingPseudotime` `slingCurveWeights` | `lines(SlingshotDataSet())` 画在教程的 `plot()` 上 |
| 沿轨迹的基因 | tradeSeq、fitGAM vignette | 1.24.0 | `evaluateK` `fitGAM` `associationTest` `startVsEndTest` `diffEndTest` `patternTest` | `plotSmoothers` `plotGeneCount` |
| 基因集打分 | UCell_Seurat vignette | 2.14.0 | `AddModuleScore_UCell` `SmoothKNN` | `FeaturePlot` `VlnPlot` |
| Scanpy 全流程 | [clustering](https://scanpy.readthedocs.io/en/stable/tutorials/basics/clustering.html)、plotting/core、paga-paul15 | 1.12.6，教程源码 9164dbd | `pp.calculate_qc_metrics` `pp.scrublet` `pp.normalize_total` `pp.log1p` `pp.highly_variable_genes` `tl.pca` `pp.neighbors` `tl.umap` `tl.leiden` `tl.rank_genes_groups` `tl.paga` `tl.dpt` | `pl.violin` `pl.scatter` `pl.scrublet_score_distribution` `pl.highly_variable_genes` `pl.pca_variance_ratio` `pl.umap` `pl.rank_genes_groups_dotplot` `pl.dotplot` `pl.stacked_violin` `pl.paga` |
| Python pseudobulk、TF 活性 | [decoupler rna_psbk](https://decoupler.readthedocs.io/en/latest/notebooks/scell/rna_psbk.html)，PyDESeq2 plot_pasilla | 2.3.1，0.7.0 | `pp.pseudobulk` `pp.filter_samples` `pp.filter_by_expr` `mt.ulm`，`DeseqDataSet` `DeseqStats` | `pl.filter_samples` `pl.filter_by_expr` `pl.volcano` `pl.barplot`，`plot_dispersions` `plot_MA` |
| 自动注释 | celltypist_tutorial.ipynb | 1.7.1 | `celltypist.annotate` | `celltypist.dotplot`，`sc.pl.umap` |

## 和教程不一样的地方（有意的）

- Seurat DE 教程用 `FindMarkers(test.use = "DESeq2")`。它不能带协变量，所以这里把 `AggregateExpression` 的计数交给 DESeq2 本身，才能处理配对和批次。
- `scDblFinder`、`decontX`、`emptyDrops` 按单个样本运行，这是各包教程的要求。
- Scanpy 1.12 的 `sc.external.pp.harmony_integrate` 与 harmonypy 2 不兼容，会报形状错误，脚本直接调用 `harmonypy.run_harmony`。
- DropletUtils 教程里那条红色拟合线，在 1.30 里已没有对应数据，照抄会画出错误的线，已去掉。

## 官方没有对应绘图函数的图

| 图 | 用什么代替 |
| --- | --- |
| barcode 排序曲线、emptyDrops | DropletUtils 教程的 base R 代码 |
| 双胞分数分布 | scDblFinder 教程的 `hist()` |
| slingshot 曲线 | 教程的 `plot()` + `lines()`，包只提供 `lines` 方法 |
| 每个样本的细胞比例散点 | speckle 教程的 `stripchart()` |
| 组间差异的火山图 | DESeq2 没有，用 EnhancedVolcano |
