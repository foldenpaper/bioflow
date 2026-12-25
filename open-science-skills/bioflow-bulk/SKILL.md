---
name: bioflow-bulk
description: Bulk RNA-seq with official packages and their own plotting functions - DESeq2, edgeR, limma-voom, clusterProfiler/enrichplot, fgsea, GSVA, WGCNA, survival/survminer. Use for bulk, 转录组, 差异表达, 火山图, GO/KEGG 富集, GSEA, WGCNA, 生存分析, TCGA.
---

# Bulk 转录组（官方包、官方函数）

总规则见 `bioflow-start`：分析和图都调用官方函数，不导出 CSV 自己画。每一步的官方出处、函数名和核对过的版本在 `references/official_sources.md`，写代码前先看对应那几行。

## 步骤

| 步 | 脚本 | 图来自 |
| --- | --- | --- |
| 1 质控和差异 | `scripts/01_deseq2.R` | DESeq2、pheatmap、EnhancedVolcano |
| 2 用另两种方法复核 | `scripts/02_edger_limma.R` | edgeR、limma |
| 3 GO / KEGG / MSigDB | `scripts/03_enrichment_clusterprofiler.R` | enrichplot |
| 3b 只要 GSEA | `scripts/04_fgsea.R` | fgsea |
| 4 每个样本的通路分数 | `scripts/05_gsva.R` | pheatmap |
| 5 共表达模块（15 个样本以上） | `scripts/06_wgcna.R` | WGCNA |
| 6 生存 | `scripts/07_survival.R` | survminer、timeROC |

用法：复制脚本到课题文件夹，把脚本开头 `P` 里要改的写进 `params.json`，`Rscript 脚本 params.json`。

## 输入

- 差异分析要原始整数计数。FPKM、TPM、log 值不行；芯片数据用 limma，不用 DESeq2。
- 样本表第一列是样本名，后面是分组、批次、配对编号。脚本会检查样本名是否对得上。

## 会出错但不报错的地方

- 批次写进设计 `~ 批次 + 分组`。ComBat、`removeBatchEffect` 的结果只用来画 PCA 和热图，不能再拿去做差异。批次和分组完全重合时任何方法都救不了，先问用户。
- 参照组必须写明，否则正负号可能反。
- 收缩后的 LFC（apeglm）用来排序和画图，p 值仍是原来的检验。
- 要说“变化超过 2 倍且显著”，用 `lfc_threshold`，不要先按 padj 再按倍数筛。
- GSEA 用带符号的检验统计量排序，不用 p 值，也不用裸 LFC。
- 富集的背景是“检测过的基因”，不是全基因组。
- 生存分析的“最佳截断点”会挑出好看的 p 值，只能探索。KM 用中位数，Cox 要看 `cox.zph`。
- WGCNA 少于 15 个样本不做。

## 官方没有对应函数的图

见 `references/official_sources.md` 最后一节。用到时在图注里写明。
