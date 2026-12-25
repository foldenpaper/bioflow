# Bulk：每一步的官方出处

2026-12-25 核对。“读到的版本”指实际打开并对照过的教程版本；R 教程随包安装，用 `vignette()` 可看到同一份。

| 步骤 | 官方教程 | 读到的版本 | 分析函数 | 出图函数 |
| --- | --- | --- | --- | --- |
| 差异分析 | [DESeq2 vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html) | 1.50.2 | `DESeqDataSetFromMatrix` `DESeq` `results` `lfcShrink` `vst` | `plotPCA` `plotMA` `plotCounts` `plotDispEsts`；样本距离和基因热图按教程用 `pheatmap` |
| 火山图 | EnhancedVolcano vignette | 1.28.2 | | `EnhancedVolcano` |
| 复核 | edgeR User's Guide 1.4 节和第 4 章案例 | 4.8.2 | `DGEList` `filterByExpr` `normLibSizes` `glmQLFit` `glmQLFTest` `glmTreat` `topTags` | `plotMDS` `plotBCV` `plotQLDisp` `plotMD` |
| 复核 | limma User's Guide 第 15 章 | 3.66.0 | `voom` `lmFit` `eBayes` `treat` `topTable` | `voom(plot=TRUE)` `plotSA` `volcanoplot` `vennDiagram` |
| 富集 | [clusterProfiler book](https://yulab-smu.top/biomedical-knowledge-mining-book/) 的 go-enrichment、kegg-enrichment、universal-enrichment、enrichplot 各章 | 4.18.4，enrichplot 1.30.5，书源码 3aaec00 | `bitr` `enrichGO` `simplify` `enrichKEGG` `gseGO` `GSEA` | `dotplot` `barplot` `cnetplot` `emapplot` `ridgeplot` `gseaplot2` |
| GSEA | fgsea-tutorial vignette | 1.36.2 | `fgsea` `collapsePathways` `gmtPathways` | `plotEnrichment` `plotGseaTable` |
| 通路分数 | GSVA vignette | 2.4.9 | `gsvaParam` `ssgseaParam` `gsva`，limma | 无，教程用 base `heatmap` |
| 共表达 | WGCNA 包内帮助页 | 1.74 | `pickSoftThreshold` `blockwiseModules` `moduleEigengenes` | `plotDendroAndColors` `labeledHeatmap` `plotEigengeneNetworks` `verboseScatterplot` |
| 生存 | survminer vignettes、survival 帮助页 | 0.5.2，3.8-12 | `survfit` `coxph` `cox.zph` `surv_cutpoint` | `ggsurvplot` `ggforest` `ggcoxzph` |
| 时间依赖 ROC | timeROC 帮助页 | 0.4.1 | `timeROC` | `plot()` 方法 |

WGCNA 作者的教程网站（horvath.genetics.ucla.edu）核对当天打不开，步骤按包内帮助页写，能打开后要再对一遍。

## 和教程不一样的地方（有意的）

- 富集的 `universe` 总是给检测过的基因；clusterProfiler 默认是全部有注释的基因。
- 火山图用校正后的 p 值；EnhancedVolcano 教程用原始 p 值。
- `estimateDisp` 只为了画 `plotBCV`，edgeR 4 的拟合本身不再需要它。

## 官方没有对应绘图函数的图

| 图 | 用什么代替 |
| --- | --- |
| DESeq2 火山图 | EnhancedVolcano |
| 样本距离热图、基因热图 | DESeq2 教程用的 `pheatmap` |
| GSVA 分数热图 | `pheatmap`（教程是 base `heatmap`） |
| WGCNA 软阈值曲线 | base `plot()`，包里没有函数 |

## 还没做成脚本的官方函数

用户点到时照官方帮助页直接用，不要手画：`MuSiC::Prop_heat_Est`、`RRHO2::RRHO2_heatmap`、`Mfuzz::mfuzz.plot`、`STRINGdb$plot_network`、`variancePartition::plotVarPart`、`plot(glmnet::cv.glmnet())`、`pROC::plot.roc`、`plot(rms::nomogram())`、`plot(rms::calibrate())`、`randomForest::varImpPlot`、`limma::barcodeplot`、`ConsensusClusterPlus(plot = "pdf")`。这些只按包名记下，还没逐个跑过。
