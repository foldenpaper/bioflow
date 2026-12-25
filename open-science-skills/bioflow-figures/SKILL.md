---
name: bioflow-figures
description: Make, redraw or combine publication figures using each package's own plotting function, never a hand-drawn imitation. Use for 出图, 改图, 重画, 拼图, 配色, 字体, Figure 1, 投稿图.
---

# 出图（只用官方绘图函数）

## 顺序

1. 先问这张图说明哪一句结论。不说明结论的放补充材料。
2. 找到算出这个结果的**对象**（Seurat、CellChat、DESeqResults、enrichResult、AnnData），用它自己包里的绘图函数画。对象没有了就重算，不要从 CSV 手画。
3. 查 `references/plot_index.md`：想要的图 → 官方函数。
4. 只通过官方参数和主题改外观。
5. 存成矢量 PDF，再打开看一遍：标签重叠、字太小、图例被裁。

## 可以改什么

| 可以 | 怎么改 |
| --- | --- |
| 配色 | 函数自己的参数：`cols`、`color.use`、`palette`、`col` |
| 字号、去背景 | ggplot 对象后面加 `theme()`；base 图用 `par()`；Scanpy 用 `sc.set_figure_params()` |
| 标哪些基因 | `selectLab`、`features`、`LabelPoints` |
| 图的大小 | 保存时的宽高 |

不改：坐标范围以外的点不能悄悄删，不改点的位置、不改统计标注、不把两张图的数据拼成一张。改了坐标轴范围要在图注里写明。

同一种细胞在所有图里用同一个颜色：定一个命名向量，传给每个函数的配色参数。用户没要求时用官方默认配色。

## 拼图

- ggplot 系（Seurat、enrichplot、survminer、EnhancedVolcano）：`patchwork` 或 `cowplot::plot_grid`，两者都是 Seurat 教程里用的。
- ComplexHeatmap、CellChat 热图：`draw(ht1 + ht2)`。
- base 图（plotMA、circle 图）：单独存 PDF，在 Illustrator 或 Affinity 里拼。不要截图。
- 每个子图保持自己的比例，不拉伸。

## 图注

每张图写：函数和包版本、检验方法、每组样本数、重复单位、阈值。不是包自带的图，写明用了什么代替。
