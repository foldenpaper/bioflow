---
name: bioflow-single-cell
description: Single-cell and single-nucleus RNA-seq with official packages and their own plotting functions - Seurat or Scanpy clustering, decontX, scDblFinder, Harmony, annotation, pseudobulk DESeq2, propeller composition, CellChat v2, slingshot/tradeSeq, UCell. Use for 单细胞, scRNA-seq, snRNA-seq, 10x, UMAP, 注释, 细胞通讯, 拟时序.
---

# 单细胞分析（官方包、官方函数）

总规则见 `bioflow-start`：分析和图都调用官方函数，不导出 CSV 自己画。每一步的官方出处、函数名和核对过的版本在 `references/official_sources.md`，写代码前先看对应那几行。

## 选路线

默认 R 路线（Seurat），因为 CellChat、slingshot、propeller 都直接接 Seurat 对象。用户已有 h5ad 或指定 Python 时走 Scanpy。同一个课题只走一条，不混着算。

## 步骤

| 步 | 脚本 | 图来自 | 先决定什么 |
| --- | --- | --- | --- |
| 0 每个样本单独做：空液滴、环境 RNA、双胞 | `scripts/00_droplet_qc.R` | celda、scDblFinder 教程 | 有没有 raw 矩阵 |
| 1 质控到聚类，可选 Harmony | `scripts/01_seurat_cluster.R` | Seurat | 先看 `01_qc` 小提琴图再定阈值 |
| 2 注释 | `scripts/02_annotate.R` | Seurat | marker 出自哪篇文献 |
| 3 组间差异 | `scripts/03_pseudobulk_de.R` | DESeq2、EnhancedVolcano、Seurat | 参照组、配对或批次 |
| 4 细胞比例 | `scripts/04_composition_propeller.R` | speckle | 样本是否配对 |
| 5 细胞通讯 | `scripts/05_cellchat.R` | CellChat v2 | 数据库子集、`type` |
| 6 轨迹 | `scripts/06_trajectory_slingshot_tradeseq.R` | slingshot 教程、tradeSeq | 起点和理由 |
| 7 基因集打分 | `scripts/07_signature_ucell.R` | Seurat | 完整的已发表基因集 |
| Python 1 质控到聚类、PAGA | `scripts/11_scanpy_cluster.py` | `sc.pl` | 同步骤 1 |
| Python 2 pseudobulk 与 TF 活性 | `scripts/12_decoupler_pseudobulk.py` | `dc.pl`、PyDESeq2 | 同步骤 3 |
| Python 3 自动注释 | `scripts/13_celltypist.py` | CellTypist | 物种和组织对得上的模型 |

用法：复制脚本到课题文件夹，把脚本开头 `P` 里要改的写进 `params.json`，`Rscript 脚本 params.json`。教程里的数值（200、2500、5 %、10 个 PC、0.5）是 PBMC 的，不能照搬。

## 会出错但不报错的地方

- 线粒体：肝细胞、心肌、肌肉正常就有 20-40 %。套 5 % 会把健康细胞删光。小鼠基因是 `^mt-`。
- 组间差异只用步骤 3 的样本层面结果。`FindMarkers` 在细胞层面的 p 值只说明群的特征，不能当组间结论。
- Harmony 只校正降维坐标，不动表达量；差异分析永远用原始计数。批次和分组完全重合时，校正会把生物差异一起抹掉，先问用户。
- 环境 RNA 会抬高分泌蛋白（肝里的 Alb、Saa1），做细胞通讯前先处理。
- CellChat 的 `UNRELIABLE VALUE … random numbers` 警告：置换的随机数在主进程里按 `seed` 定好，测试时重算结果完全一致，可以忽略。气泡图默认画所有细胞对，类型多时字会挤成一团，用 `sources`、`targets` 只留要看的。
- 通讯数目随细胞数变，两组细胞数差很多时，差异只能当线索。
- 注释留“Unassigned”，marker 定不了的不要硬给名字。
- 轨迹只在一个连续过程里做，不要把整张图丢进去。

## 官方没有对应函数的图

见 `references/official_sources.md` 最后一节。用到时在图注里写明。
