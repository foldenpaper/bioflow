# 方法卡图库（给人看的中文版）

每张卡的中文说明在 `methods/<id>/README.zh.md`，预览图用该卡基准里的玩具数据画出，样式来自 style.json。
agent 只读英文的 card.yaml；这里由 `python -m bioflow methods --gallery` 生成，不要手改。

## 01_qc_preprocessing

### [批量转录组样本质控与 PCA](bulk_qc_filter/README.zh.md) · `bulk_qc_filter` · verified

过滤低表达基因，检查测序深度和样本间相关性，找出离群样本，并画 PCA。

![bulk_qc_filter](bulk_qc_filter/preview.png)

## 03_annotation

### [单细胞聚类 + 标志基因注释](leiden_marker_annotation/README.zh.md) · `leiden_marker_annotation` · verified

先用 Leiden 把细胞分群，再按你给的标志基因给每个群起细胞类型名；匹配不上的群标成 Unassigned。

![leiden_marker_annotation](leiden_marker_annotation/preview.png)

## 04_differential

### [批量转录组差异表达（DESeq2）](bulk_deseq2/README.zh.md) · `bulk_deseq2` · verified

用 PyDESeq2 比较两组样本的基因表达，找出上调、下调的基因；以样本（生物学重复）为单位。

![bulk_deseq2](bulk_deseq2/preview.png)

## 06_spatial_domain

### [BANKSY 空间区域划分](banksy_spatial_domains/README.zh.md) · `banksy_spatial_domains` · verified

把每个点自己的表达和它周围邻居的表达合在一起再聚类，划出空间上连成片的组织区域（niche）。用作者的 pybanksy 包。

![banksy_spatial_domains](banksy_spatial_domains/preview.png)

## 11_enrichment

### [预排序基因集富集（GSEA）](gsea_prerank/README.zh.md) · `gsea_prerank` · verified

把差异分析的统计量从高到低排好，看某个通路的基因是集中在顶端（上调）还是底端（下调）。

![gsea_prerank](gsea_prerank/preview.png)

## 14_survival

### [生存分析（KM 曲线、log-rank、Cox 回归）](survival_cox_km/README.zh.md) · `survival_cox_km` · verified

看基因表达或分组和病人生存时间的关系：Cox 回归给每个基因一个风险比（HR），可以同时校正年龄、分期等临床因素。

![survival_cox_km](survival_cox_km/preview.png)
