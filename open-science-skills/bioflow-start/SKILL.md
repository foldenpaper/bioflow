---
name: bioflow-start
description: Entry point for a bioinformatics analysis in Open-Science. Use first when the user names a dataset, a GSE/PRJCA accession, a question or a figure to make (开始分析, 新课题, 这个数据怎么做, 重画图). Routes to the bulk, single-cell, server and figure skills and enforces the official-package rule.
---

# 开始一个分析

## 一条总规则：用官方的

用户的要求：**官方包、官方教程、官方函数，做分析，也做图。**

1. 每一步先找到这个包的官方教程，按装在机器上的版本读：R 用 `browseVignettes("包名")` 或 `vignette()`，没有 vignette 就看 `?函数名` 和官网；Python 看官方文档的 tutorial。
2. 分析和出图都调用包自己的函数。不要把结果导成 CSV 再用 matplotlib / ggplot2 自己画一张“差不多的”。
3. 官方没有对应绘图函数时，依次用：官方教程里那段画图代码；同一问题的另一个成熟包的函数。并在图注和回复里写明“这张不是某某包自带的图”。
4. 不凭记忆写函数名和参数。拿不准就 `args(函数)`、`?函数` 查，查不到就说没有。
5. 只用成熟、常用的包。细胞通讯用 CellChat v2，不用 LIANA。小众包、只在 GitHub 上的新包，先问用户。

## 开始前

日常分析不用出长计划。只有新课题、换分组或换统计方法时，先用几行写给用户看，点头再跑：

- 比较组：谁对谁，参照组是哪个
- 重复单位：病人 / 动物 / 样本，每组几个；配对还是独立
- 批次：测序批次、中心、平台，是否和分组绑在一起
- 主要检验和校正方法

每组只有 1 个样本：只描述，不检验。每组 2 个：标明是探索性。细胞不是重复。

## 交给哪个 skill

| 手里的东西 | 用 |
| --- | --- |
| bulk RNA-seq 计数、差异表、富集、GSVA、WGCNA、生存 | `bioflow-bulk` |
| 10x 矩阵、Seurat / h5ad 对象、注释、细胞通讯、轨迹 | `bioflow-single-cell` |
| 已有结果要出图、改图、拼图 | `bioflow-figures` |
| 要在服务器上跑、装包、搬数据 | `bioflow-server` |
| 空间转录组、蛋白、代谢 | 还没有对应 skill：按上面的总规则，直接照官方教程做 |

## 交付时说清楚

- 每张图写一行出处：`函数名（包 版本），教程链接`。
- 实际跑过的和没跑过的分开写。报错、跳过的步骤照实写。
- 没有显著结果也是结果，不为了显著性换阈值、换方法重跑。
