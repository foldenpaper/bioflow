# BANKSY 空间区域划分

把每个点自己的表达和它周围邻居的表达合在一起再聚类，划出空间上连成片的组织区域（niche）。用作者的 pybanksy 包。

**什么时候用**：空间转录组（Visium、Xenium 等）想找组织分区，而不只是细胞类型。

**输入**：已标准化（log1p）的空间 AnnData，`obsm['spatial']`；多张切片要有 `obs['sample']` 或 `library_id`，邻居只在同一张切片里找。

**输出**：`obs['cell_type']`（区域名）、BANKSY PCA、UMAP 和空间图数据 `spatial_domains`。

**可调参数**

| 参数 | 默认 | 作用 |
| --- | --- | --- |
| `lambda_param` | 0.8 | 邻居信息的权重，0 = 只看自己（像普通聚类），越大越看重周围 |
| `k_geom` | 15 | 每个点看多少个邻居 |
| `resolution` | 0.5 | 分区细度 |
| `markers` | 必填 | 给区域命名用的标志基因；不想命名就设 `allow_unlabelled=True` |

**注意**：空间区域和细胞通讯（slot 05）是两件事，分开分析。

![预览](preview.png)

左：空间图按区域着色；右：同样的结果在 UMAP 上。
