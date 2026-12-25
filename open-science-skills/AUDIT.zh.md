# 旧卡片逐张核对（单细胞和 bulk）

2026-12-25，按代码逐张读的。范围是 `omics_single_cell` 和 `omics_bulk` 两个 skill 引用到的卡片。

## 结论

- **计算**：大多数卡片确实调用官方包，不是自己写的统计。有几张加了自己的步骤或重写了官方流程，下面标了“否”或“部分”。
- **出图**：只有 `cellchat_v2_ccc` 用官方函数画了图，但把颜色换成了 BioFlow 的。其余卡片都是导出 CSV，再由 `bioflow/plots.py`（2741 行 matplotlib）手画，包括火山图、点图、GSEA 曲线、WGCNA 树、KM 曲线、列线图。
- **原因**：`style.json` 的样式锁定要求所有图走同一套 matplotlib 代码。`skills/figures.md` 里已经写着“官方绘图函数优先”，但出图配方没有照做。
- **处理**：新的 5 个 skill 不用 `bioflow.plots`、`style.json` 和出图配方，直接调官方函数，用官方默认外观。旧卡片一张没改，仍可照旧运行。

表里的“手画”包括两种情况：出图配方用 `bioflow/plots.py` 画了，或卡片只导出 CSV，留给后面手画。

## 单细胞

| 卡片 | 计算调用 | 计算与官方一致 | 原来的图 | 新 skill 怎么做 |
| --- | --- | --- | --- | --- |
| `qc_mad_filtering` | `sc.pp.calculate_qc_metrics` | 部分：MAD 离群和线粒体上限是自己写的 | 无 | 按教程看 `VlnPlot` / `sc.pl.violin` 后手动定阈值 |
| `normalize_hvg_pca` | `sc.pp`、`sc.tl.pca` | 是，参数与教程不同（1e4、`seurat_v3`） | 无 | 按教程默认值；`VariableFeaturePlot`、`ElbowPlot` |
| `cell_calling_emptydrops` | `DropletUtils::barcodeRanks`、`emptyDrops` | 是 | 无 | 教程的排序曲线 |
| `ambient_decontx` | `decontX::decontX` | 部分：样本不均衡时会改成合并运行 | 无 | 每个样本单独跑；`plotDecontXContamination` |
| `doublet_scdblfinder` | `scDblFinder::scDblFinder` | 部分：先把小群并进最大群 | 无 | 按教程默认 |
| `doublet_scrublet` | `sc.pp.scrublet` | 部分：小样本换了自定的主成分数和模拟比例 | 无 | 教程默认；`scrublet_score_distribution` |
| `harmony_integration` | `sc.pp.harmony_integrate` 或 `harmonypy` | 是 | 手画 UMAP | `RunHarmony`，`DimPlot` 前后对比 |
| `scvi_integration` | `scvi.model.SCVI` | 是 | 手画 UMAP | 第一批没做 |
| `leiden_marker_annotation` | `sc.tl.leiden`、`score_genes`、`rank_genes_groups` | 部分：命名用的分数阈值是自己定的 | 手画 UMAP 和点图，点图数值也重算了 | `DotPlot` 看 marker，再 `RenameIdents` |
| `celltypist_reference_annotation` | `celltypist.annotate` | 是 | 手画 | `celltypist.dotplot`、`sc.pl.umap` |
| `cluster_purity_rogue` | `ROGUE` | 是 | 手画 | 小众包，没放进来 |
| `cnv_malignancy_inference` | `infercnvpy.tl.infercnv` | 部分：恶性判定是自己写的 | 手画 | 没放进来，要用时照 infercnvpy 或 inferCNV 教程 |
| `cytotrace2_potency` | 只取了 CytoTRACE 2 的模型权重 | **否**：前处理和平滑是重写的，另有一套自制的 GCS | 手画 | 没放进来，要用时直接调 `cytotrace2()` 和 `plotData()` |
| `pseudobulk_deseq2` | `decoupler`、`PyDESeq2` | 是；收缩失败时不提示 | 手画火山图和样本点图 | `AggregateExpression` + DESeq2；或 `dc.pl`、PyDESeq2 自带图 |
| `composition_clr_limma` | 自己做 CLR 变换，再用 limma | 部分：变换和自由度上限是自己加的 | 手画 | 换成 speckle 的 `propeller` 和 `plotCellTypeProps` |
| `cellchat_v2_ccc` | `CellChat` 全套 | 是 | 官方函数，颜色被替换 | 官方颜色；补上弦图、贡献图、`rankNet` 等教程里有而卡片没有的 |
| `liana_consensus_ccc` | `liana` | 是 | 手画气泡图 | 按你的偏好不用 |
| `paga_dpt_trajectory` | `sc.tl.paga`、`sc.tl.dpt` | 是 | 手画；`sc.pl.paga` 调用了但没出图 | `sc.pl.paga`、`sc.pl.umap` |
| `trajectory_slingshot_tradeseq` | `slingshot`、`fitGAM` | 是 | 手画曲线和热图 | 教程画法、`plotSmoothers`、`plotGeneCount` |
| `sc_geneset_scoring` | `UCell`、`AUCell` | 是 | 手画 | `AddModuleScore_UCell` + `FeaturePlot` |

## Bulk

| 卡片 | 计算调用 | 计算与官方一致 | 原来的图 | 新 skill 怎么做 |
| --- | --- | --- | --- | --- |
| `bulk_qc_filter` | DESeq2 `vst`、edgeR `filterByExpr`、rrcov、scuttle | 是；PCA 照 `plotPCA` 重算 | 手画 PCA、树、密度 | `plotPCA`、`pheatmap`、`plotMDS` |
| `bulk_deseq2` | `DESeq`、`results`、`lfcShrink` | 是 | 手画火山图、MA、离散度 | `plotMA`、`plotDispEsts`、`plotCounts`、`EnhancedVolcano` |
| `bulk_edger_qlf` | `glmQLFit`、`glmQLFTest` | 是 | 手画 | `plotBCV`、`plotQLDisp`、`plotMD` |
| `bulk_limma_voom` | `voom`、`eBayes` | 是 | 手画 | `voom(plot=TRUE)`、`plotSA`、`volcanoplot` |
| `bulk_de_consensus` | 上面三张的交集 | 是 | 手画 upset | `limma::vennDiagram` |
| `bulk_wilcoxon` | edgeR 标准化 + `wilcox.test` | 是，照原作者代码 | 手画 | 第一批没做 |
| `bulk_batch_correction` | `ComBat_seq`、`variancePartition` | 是 | 手画 | 批次写进设计；第一批没做校正 |
| `gsea_prerank` | `fgsea` | 是 | 曲线在 Python 里重算后手画 | `plotEnrichment`、`plotGseaTable` |
| `ora_hypergeom` | `enricher`、`enrichGO`、`enrichPathway` | 是；会去掉计数为 0 的条目后重算 BH | 手画点图 | enrichplot 全套 |
| `tf_pathway_activity` | `dc.mt.ulm` | 是 | 手画 | `dc.pl.barplot`、`dc.pl.volcano` |
| `tf_upstream_regulators` | ChEA3 网站接口、HOMER | 是 | 手画 | 第一批没做 |
| `geneset_camera_fry` | limma `camera`、`fry` | 是 | 手画 | 第一批没做；官方图是 `barcodeplot` |
| `sample_gsva_ssgsea` | `GSVA`、limma | 是 | 手画热图 | `pheatmap`，GSVA 没有绘图函数 |
| `netbid2_driver_activity` | `NetBID2::cal.Activity` | 部分：网络在外面生成 | 手画 | 小众包，没放进来 |
| `bulk_deconvolution_music` | `MuSiC::music_prop` | 是 | 手画 | 第一批没做 |
| `bayesprism_deconv` | `BayesPrism` | 是 | 手画 | 第一批没做 |
| `bulk_deconvolution_nnls` | 自己写的 NNLS | **否**：没有官方包 | 手画 | 不用，换 MuSiC 或 BayesPrism |
| `bulk_immune_infiltration` | MCPcounter、estimate、EPIC、xCell 等 | 是；组间检验是自己加的 `wilcox.test` | 手画箱线图 | 第一批没做 |
| `bulk_wgcna` | `blockwiseModules` 等 | 是；挑不出软阈值时自动查表给一个 | 手画树和热图 | `plotDendroAndColors`、`labeledHeatmap`；挑不出就停下来 |
| `survival_cox_km` | `survfit`、`coxph`、`cox.zph` | 是 | 手画 KM、森林图 | `ggsurvplot`、`ggforest`、`ggcoxzph` |
| `bulk_prognostic_model` | glmnet、timeROC、rms | 是 | 手画，含列线图 | 时间依赖 ROC 已做，其余第一批没做 |
| `bulk_ml_biomarkers` | glmnet、randomForest、caret、pROC | 是 | 手画 | 第一批没做 |
| `subtype_consensus_ntp` | ConsensusClusterPlus、CMScaller | 是 | 官方图被关掉，另外手画 | 第一批没做 |
| `scissor_phenotype_cells` | `Scissor` | 是 | 手画 | 第一批没做 |
| `bulk_multigroup_rescue` | RRHO2、Mfuzz，另有自己写的挽救率 | 部分 | 手画 | 第一批没做；官方图是 `RRHO2_heatmap`、`mfuzz.plot` |
| `ppi_stringdb_hubs` | STRINGdb、igraph | 是 | 手画 | 第一批没做；官方图是 `plot_network` |
| `target_prioritization` | 自己写的打分 | **否**：没有官方包 | 手画 | 不用 |

这里的“是”指代码调用了官方函数、步骤与教程相符，不表示重新验证过数值。
