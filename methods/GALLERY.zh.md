# 方法卡图库（给人看的中文版）

每张卡的中文说明在 `methods/<id>/card.zh.yaml`，预览图用该卡基准里的玩具数据画出，样式来自 style.json。
agent 只读英文的 card.yaml；这里由 `python -m bioflow methods --gallery` 生成，不要手改。

## 01_qc_preprocessing · 质控、环境 RNA、双细胞、标准化

### [批量转录组样本质控与 PCA](bulk_qc_filter/card.zh.yaml) · `bulk_qc_filter` · verified

过滤低表达基因，检查测序深度和样本间相关性，找出离群样本，并画 PCA。

![bulk_qc_filter](bulk_qc_filter/preview.png)

左：PCA（基准里故意放了一个离群样本 Sham_1）；右：样本间相关性热图（按 DESeq2 vignette 的距离聚类排序）。

### [左删失缺失值填补（MinProb 或半最小值）](impute_left_censored/card.zh.yaml) · `impute_left_censored` · verified

在有效值过滤之后，当缺失主要发生在检测限以下（低丰度区间更常缺失）时使用；这是非标记定量蛋白组（label-free proteomics）和 LC-MS 代谢组的典型情形。

### [代谢组质控（混合 QC RSD、80% 规则）、PQN 标准化与 log2 转换](metab_qc_normalize/card.zh.yaml) · `metab_qc_normalize` · verified

非靶向或靶向 LC-MS / GC-MS / NMR 峰表（样本 × 代谢物，线性峰面积或峰高），支持有或无混合 QC 质控进样（`obs` 中 `sample_type = QC`）。

### [对数标准化、高变基因（HVG）选择与 PCA 降维](normalize_hvg_pca/card.zh.yaml) · `normalize_hvg_pca` · verified

在构建近邻图、聚类和可视化之前的标准预处理步骤。

### [蛋白组强度质控、有效值过滤与中位数标准化](prot_qc_normalize/card.zh.yaml) · `prot_qc_normalize` · verified

蛋白或肽段水平的非标记定量强度矩阵（MaxQuant LFQ、DIA-NN `pg_matrix`、Spectronaut 或任意样本 × 蛋白表），在缺失值填补与差异丰度检验前使用。

### [基于自适应 MAD 的单细胞质控过滤](qc_mad_filtering/card.zh.yaml) · `qc_mad_filtering` · verified

任何液滴单细胞/单细胞核数据集的默认第一步质控。按每个样本的中位数绝对偏差（MAD）自适应设定阈值，代替固定一刀切门槛。

### [基于 decontX 的贝叶斯环境 RNA 去污染](ambient_decontx/card.zh.yaml) · `ambient_decontx` · contract

存在裂解细胞环境 RNA 游离污染（ambient RNA soup）的液滴式 scRNA-seq 或 snRNA-seq 文库（例如受损或缺血实质组织向免疫液滴释放 `Alb`/`Saa1`/`S100a8`/`Hba`，或 10x/C4 运行的高 UMI 背景）。在剔除非免疫细胞、双细胞共表达门控或伪 bulk 差异表达之前，按样本（批次）在原始整数计数上运行，可选传入真实空液滴作为背景。

### [bulk RNA-seq 批次效应（ComBat-seq 校正计数、方差分解、校正前后 PCA）](bulk_batch_correction/card.zh.yaml) · `bulk_batch_correction` · contract

样本分几批处理（建库、测序批次、日期），且各处理组分散在各批次中：看批次解释了多少变异，并为作图、聚类、WGCNA 或不能把批次当协变量的机器学习步骤提供批次校正后的计数。

### [基于 EmptyDrops 的原始液滴真细胞识别](cell_calling_emptydrops/card.zh.yaml) · `cell_calling_emptydrops` · contract

在质控过滤前对未过滤的原始液滴计数矩阵（如 10x Cell Ranger `raw_feature_bc_matrix` 或 DNBelab C4 原始条形码矩阵）识别真实细胞，尤其适合同时包含高 UMI 大实质细胞（肝细胞、心肌细胞、上皮细胞）和低 UMI 小免疫细胞（T/NK 细胞、中性粒细胞、血小板）的组织，避免固定 UMI 阈值或拐点（knee）过滤丢弃小细胞。同时从未过滤空液滴估计经验环境 RNA 谱，供下游 `ambient_decontx` 使用。

### [scDblFinder 按样本双细胞检测](doublet_scdblfinder/card.zh.yaml) · `doublet_scdblfinder` · contract

液滴式 scRNA-seq 或 snRNA-seq 数据集（10x Chromium、DNBelab C4、Drop-seq）在细胞识别后、批次整合前，严格按样本（独立捕获通道）在原始整数计数上运行。在复杂多谱系组织中优于 Scrublet，因为梯度提升树结合了 kNN 双细胞密度、来源簇特征与文库大小动态，具有更高精确率/召回率及更稳健的自动阈值。

### [Scrublet 按样本双细胞检测](doublet_scrublet/card.zh.yaml) · `doublet_scrublet` · contract

液滴单细胞数据在质控之后、批次整合之前，按样本（`batch_key`）逐个运行。

## 02_integration · 批次校正与数据整合

### [基于 PCA 的 Harmony 批次整合](harmony_integration/card.zh.yaml) · `harmony_integration` · verified

同一组织存在多个样本或批次且批次效应中等时的首选快速整合方法。

### [scVI 概率隐变量批次整合](scvi_integration/card.zh.yaml) · `scvi_integration` · contract

合并单细胞 scRNA 与单细胞核 snRNA 数据、跨多项研究或存在强烈批次效应的数据集；需要在 Colab 上申请 GPU 运行时。

## 03_annotation · 聚类与细胞类型注释

### [单细胞聚类 + 标志基因注释](leiden_marker_annotation/card.zh.yaml) · `leiden_marker_annotation` · verified

先用 Leiden 把细胞分群，再按你给的标志基因给每个群起细胞类型名；匹配不上的群标成 Unassigned。

![leiden_marker_annotation](leiden_marker_annotation/preview.png)

左：UMAP 按细胞类型着色；右：标志基因点图（点大小 = 表达比例，颜色 = 平均表达）。

### [CellTypist 自动参考注释](celltypist_reference_annotation/card.zh.yaml) · `celltypist_reference_annotation` · contract

拥有匹配 CellTypist 预训练模型的人类免疫或组织单细胞数据；作为标志基因注释之外的独立参考佐证。

### [基于熵的单细胞簇纯度评估与过度聚类检验（ROGUE）](cluster_purity_rogue/card.zh.yaml) · `cluster_purity_rogue` · verified

量化单细胞聚类簇内同质性（0-1 纯度得分），用于论证聚类分辨率选择的合理性，区分无需继续拆分的纯簇（ROGUE >= 0.90）与需要更细亚群聚类的混合簇。

### [单细胞染色体拷贝数变异（CNV）推断与二倍体校准恶性细胞识别](cnv_malignancy_inference/card.zh.yaml) · `cnv_malignancy_inference` · verified

相对于二倍体非恶性参考细胞群，跨单细胞转录组推断大尺度染色体拷贝数扩增与缺失（使用按染色体排序的滑动窗口基因表达残差；安装时优先 `infercnvpy` 后端，并做二倍体校准的 z-score 判别）。

## 04_differential · 条件水平差异表达与组成分析

### [批量转录组差异表达（DESeq2）](bulk_deseq2/card.zh.yaml) · `bulk_deseq2` · verified

用 R 官方 DESeq2（没有 R 时退回 PyDESeq2）比较两组样本的基因表达，找出上调、下调的基因；以样本（生物学重复）为单位。

![bulk_deseq2](bulk_deseq2/preview.png)

左：火山图（红上调、蓝下调，虚线是阈值）；右：最显著基因每个样本一个点。

### [样本水平中心对数比（CLR）细胞组成差异检验](composition_clr_limma/card.zh.yaml) · `composition_clr_limma` · verified

跨独立样本或配对供体比较细胞类型或空间区域的相对丰度变化。

### [类 limma 经验贝叶斯调节 t 检验差异丰度分析](limma_moderated_t/card.zh.yaml) · `limma_moderated_t` · verified

连续对数尺度丰度矩阵（蛋白组 log2 强度、代谢组 log2 峰面积、芯片 log2 表达）且每组 >= 2 个生物学重复；跨特征借用方差信息，在 `n = 3-5` 的小样本场景收益最为显著。

### [基于 PyDESeq2 的伪 bulk 差异表达分析](pseudobulk_deseq2/card.zh.yaml) · `pseudobulk_deseq2` · verified

在某一细胞类型内对任意两组实验条件（`treated` vs `reference`）做比较，且每组至少有 2 个（更好 3 个以上）生物学重复。

### [三方法差异表达共识（DESeq2、edgeR、limma-voom）](bulk_de_consensus/card.zh.yaml) · `bulk_de_consensus` · verified

bulk RNA-seq 原始计数，不希望 DEG 列表只依赖一个模型的假设时：只有 DESeq2、edgeR、limma-voom 三者（或至少 min_methods 个）同方向判为显著的基因才算共识 DEG。药物挽救和靶点类文章常报告三者交集。

### [edgeR 拟似然 F 检验的批量差异表达](bulk_edger_qlf/card.zh.yaml) · `bulk_edger_qlf` · verified

具有至少 3 个生物学重复/组的 bulk RNA-seq 原始计数队列，需要用 edgeR 原版 R 包的拟似然 F 检验与 PyDESeq2 交叉印证，或用稳健经验贝叶斯 QL 离散度收缩建模过离散计数时使用。

### [limma-voom 的 bulk RNA-seq 差异表达](bulk_limma_voom/card.zh.yaml) · `bulk_limma_voom` · verified

bulk RNA-seq 原始计数，需要在 DESeq2、edgeR 之外再做一个线性模型差异分析（三方法共识），或设计需要 limma 的灵活性（配对供体、多个协变量、对比），或某个重复明显更嘈杂时用样本质量权重（quality_weights）。

### [大样本量批量队列的 Wilcoxon 秩和差异检验](bulk_wilcoxon/card.zh.yaml) · `bulk_wilcoxon` · verified

每组至少 8 例样本的人群规模人类队列；此时样本异质性远高于实验动物，参数计数模型（DESeq2、edgeR）会膨胀假阳性。

## 05_cell_communication · 配体-受体与细胞通讯

### [CellChat v2 配体-受体通讯概率与信号角色分析](cellchat_v2_ccc/card.zh.yaml) · `cellchat_v2_ccc` · contract

人或小鼠、已注释的单细胞/单核转录组的默认细胞通讯方法：按质量作用定律（trimean 表达）计算每个配体-受体对和每条信号通路的通讯概率并给出标签置换 p 值，汇总通讯次数与强度网络，用网络中心性判断发送方/接收方角色。两个及以上条件时每个条件建一个 CellChat 对象（`split_by`），再用 CellChat 自带的 merge 与 compare 函数比较。

### [LIANA 多方法共识配体-受体细胞通讯推断](liana_consensus_ccc/card.zh.yaml) · `liana_consensus_ccc` · contract

仅在用户点名要 LIANA，或想在默认的 `cellchat_v2_ccc` 之外做一次跨方法共识核对时使用：汇总多种算法（CellPhoneDB、类 CellChat、NATMI 等）得出排名聚合结果。

### [基于最优传输的距离约束空间细胞通讯分析（COMMOT）](spatial_ccc_commot/card.zh.yaml) · `spatial_ccc_commot` · verified

利用非平衡 Sinkhorn 最优传输（optimal transport）在显式扩散距离阈值（`dis_thr`）约束下，推断 Visium、Xenium 或 Stereo-seq 位点/细胞间受空间距离限制的旁分泌配体-受体信号流，并严格按组织切片隔离计算。

## 06_spatial_domain · 空间区域与微环境划分

### [Squidpy 空间近邻、空间可变基因与邻域富集分析](squidpy_spatial_stats/card.zh.yaml) · `squidpy_spatial_stats` · verified

任意位点或单细胞分辨率空间数据集：计算空间可变基因（Moran's I）并识别哪些细胞簇/区域彼此相邻聚集。

### [BANKSY 空间区域划分](banksy_spatial_domains/card.zh.yaml) · `banksy_spatial_domains` · verified

把每个点自己的表达和它周围邻居的表达合在一起再聚类，划出空间上连成片的组织区域（niche）。用作者的 pybanksy 包。

![banksy_spatial_domains](banksy_spatial_domains/preview.png)

左：空间图按区域着色；右：同样的结果在 UMAP 上。

### [空间界面检测、距离梯度与免疫排斥分析](spatial_niche_exclusion/card.zh.yaml) · `spatial_niche_exclusion` · verified

检验空间组织界面（核心 vs 边界 vs 远端）、相对于参考功能域的距离依赖性表达或通路梯度、第一环邻域组成，以及由置换校准的细胞类型间空间共定位或相互排斥关系（例如 CAF/TAM 屏障对 CD8+ T 细胞）。

## 07_spatial_deconvolution · 空间转录组细胞类型去卷积

### [cell2location 空间位点细胞类型去卷积](cell2location_deconvolution/card.zh.yaml) · `cell2location_deconvolution` · contract

具有同组织、同物种匹配单细胞参考的 Visium 或其它多细胞位点（spot）空间数据；需要 Colab GPU 运行时。

### [RCTD 与平台校正线性 CP10K 空间位点去卷积](rctd_deconvolution/card.zh.yaml) · `rctd_deconvolution` · contract

配合同物种、同组织已注释单细胞或单细胞核参考的多细胞空间转录组位点（10x Visium、Slide-seq、Stereo-seq bins）。通过原生 R 包 `spacexr::RCTD`（带平台效应标准化的泊松-对数正态混合模型）或组成匹配平台校正的线性 CP10K 加权 NNLS（当 `spacexr` 不可用或需要融合异质 snRNA+scRNA 参考时的 CPU 快速回退方案），校正跨平台基因特异捕获差异（如 snRNA 对 Visium 胞质 RNA）。

## 08_trajectory · 轨迹、拟时序与 RNA 速率

### [PAGA 图抽象与扩散拟时序（DPT）轨迹推断](paga_dpt_trajectory/card.zh.yaml) · `paga_dpt_trajectory` · verified

具有生物学合理起点的单一谱系内连续过程（如细胞分化、激活，或空间/代谢梯度）。

### [单细胞发育潜能与干性评估（CytoTRACE 2 / GCS）](cytotrace2_potency/card.zh.yaml) · `cytotrace2_potency` · verified

在不预先指定轨迹起点的情况下，利用 CytoTRACE 2 预训练基因集集成模型（人/鼠全转录组 scRNA-seq）或基因计数签名（GCS）扩散平滑，预测每个细胞的发育潜能得分（0 = 终末分化至 1 = 全能性）及潜能分级，从而辅助识别下游拟时序分析的根祖细胞簇。

### [Slingshot 多分支拟时序曲线与 tradeSeq B 样条动态差异检验](trajectory_slingshot_tradeseq/card.zh.yaml) · `trajectory_slingshot_tradeseq` · contract

从显式指定的起始簇 `start_cluster` 出发，重构分支状多谱系分化轨迹（Slingshot 最小生成树 MST + 同步主曲线），并利用 tradeSeq B 样条 GAM Wald 检验（`associationTest` 与 `patternTest`）检测轨迹关联基因及谱系分支间动态表达差异基因。

## 11_enrichment · 基因集富集、通路与转录因子活性

### [预排序基因集富集（GSEA）](gsea_prerank/card.zh.yaml) · `gsea_prerank` · verified

把差异分析的统计量从高到低排好，看某个通路的基因是集中在顶端（上调）还是底端（下调）。

![gsea_prerank](gsea_prerank/preview.png)

左：富集得分（红上调、蓝下调、灰色不显著）；右：GSEA 跑分曲线和每个基因在排序里的位置。

### [显著特征过表征富集分析（超几何检验 ORA）](ora_hypergeom/card.zh.yaml) · `ora_hypergeom` · verified

代谢组学（基于实测代谢物的通路集合）或任何仅有显著命中列表才有意义的组学；分别针对上调和下调命中列表，以全部实测特征为背景进行检验。

### [基于差异统计量的转录因子与通路活性推断（decoupler ULM）](tf_pathway_activity/card.zh.yaml) · `tf_pathway_activity` · verified

条件水平差异表达之后的默认方案，适用于任何样本规模：利用单变量线性模型（ULM）将数千个基因的差异浓缩为带正负方向的转录因子活性（CollecTRI regulons）与信号通路活性（PROGENy footprints）。因为仅依赖差异统计量，所以 3 对 3 即可运行且无需外部构网。仅当每组约 20 例以上样本、拥有上下文匹配互作网络且需要样本级活性或自身表达不变的驱动因子时，才改用 `netbid2_driver_activity`。

### [EnrichMap 空间信息加权基因集富集打分](enrichmap_spatial_scoring/card.zh.yaml) · `enrichmap_spatial_scoring` · verified

空间分辨转录组（Visium、Visium HD、Xenium、MERFISH）中，当通路或基因特征在空间上形成连续功能域或微环境时使用；通过 kNN/Delaunay 邻域平滑建模局部空间连续性、批次内 CV 基因权重（或带正负号的上下调权重）以及表达量与 CV 匹配的随机基因集零模型来计算经验 BH q 值。

### [校正基因间相关的基因集检验（CAMERA 与 fry）](geneset_camera_fry/card.zh.yaml) · `geneset_camera_fry` · verified

在两个条件之间检验预定义基因集是否整体差异调控，同时显式校正共表达基因间的相关性（CAMERA 使用方差膨胀因子 VIF 做竞争性检验，fry 使用快速旋转检验做自洽检验）。

### [NetBID2 样本级隐性驱动因子活性与差异活性分析（TF/SIG 互作网络）](netbid2_driver_activity/card.zh.yaml) · `netbid2_driver_activity` · verified

在 bulk RNA-seq、蛋白组或配对多组学队列中，利用上下文特异性互作网络（SJARACNe 或 NetBID2 内置的 145 套 TCGA/GTEx/TARGET 网络），计算转录因子（TF）与信号蛋白（SIG——激酶、受体、表观遗传/代谢调控因子）的样本级调控活性及重复水平的差异活性（DA），尤其用于发现自身 mRNA 或蛋白丰度平稳但调控网络活性显著改变的“隐性驱动因子”。对比默认卡 `tf_pathway_activity`：仅在每组约 20 例以上样本、拥有待测样本之外构建的外部网络且关心单样本活性或信号蛋白时选用；小型动物实验（每组 3-6 只）或只需快速带符号 TF/通路汇总时继续用 `tf_pathway_activity`。

### [激酶-底物富集分析（Wiredja 等 KSEA 精确 z 分数）](phospho_ksea/card.zh.yaml) · `phospho_ksea` · contract

带有生物学重复的磷酸化蛋白组差异丰度表，位点已精确定位到单一残基标识符（`GENE_S123`），并配合整理好的激酶-底物网络（如 PhosphoSitePlus / NetworKIN）。

### [样本水平基因集变异分析与单样本 GSEA（GSVA / ssGSEA）](sample_gsva_ssgsea/card.zh.yaml) · `sample_gsva_ssgsea` · verified

当需要为条件比较、生存建模或分子分型计算单样本通路活性得分时，用于 bulk RNA-seq、伪 bulk、蛋白组或代谢组样本矩阵。

### [基于细胞内基因排序的单细胞基因签名打分（UCell 与 AUCell）](sc_geneset_scoring/card.zh.yaml) · `sc_geneset_scoring` · verified

独立于数据集细胞组成构成，按单细胞或空间位点对功能基因签名、细胞状态程序或代谢基因集打分（UCell Mann-Whitney U 秩统计量或 AUCell 顶部排序恢复 AUC）。在跨子集或跨实验条件比较打分时优于 Seurat `AddModuleScore`。

### [差异基因的上游转录因子（ChEA3、HOMER 已知 motif）](tf_upstream_regulators/card.zh.yaml) · `tf_upstream_regulators` · verified

一份差异基因列表（上调和下调分开查询），问题是哪些转录因子可能位于变化上游，例如药物机制 PPT 里的转录因子页。ChEA3 按 ChIP-seq 和共表达等库的靶基因重叠给转录因子排序；HOMER 检查其结合 motif 是否在启动子中富集。

## 12_composition · 批量样本细胞比例去卷积

### [用 MuSiC 估计 bulk 样本的细胞类型组成（多个体单细胞参考）](bulk_deconvolution_music/card.zh.yaml) · `bulk_deconvolution_music` · verified

用同组织、多个个体的单细胞数据作参考，调 R 的 MuSiC 估计每个 bulk 样本里各细胞类型的比例。

### [贝叶斯细胞类型比例与表达谱去卷积（BayesPrism）](bayesprism_deconv/card.zh.yaml) · `bayesprism_deconv` · contract

以单细胞图谱为参考，利用两阶段贝叶斯多项式-Dirichlet 吉布斯采样（先推断细胞类型组成，再用经验贝叶斯队列参考更新来校正平台尺度差异并推断细胞类型特异性表达）对 bulk RNA-seq 原始或线性计数矩阵进行去卷积。

### [基于单细胞特征签名与 NNLS 的批量样本细胞组成去卷积](bulk_deconvolution_nnls/card.zh.yaml) · `bulk_deconvolution_nnls` · verified

当方案中同时拥有同物种、同组织已注释的单细胞数据集时，对 bulk RNA-seq 估计每个样本中各细胞类型的 mRNA 比例，从而区分真实的基因表达变化与细胞组成比例偏移。

### [bulk 样本免疫与基质细胞浸润（MCP-counter / mMCP-counter、ESTIMATE、quanTIseq、EPIC、xCell、ssGSEA-28、CIBERSORT）](bulk_immune_infiltration/card.zh.yaml) · `bulk_immune_infiltration` · verified

组织的 bulk RNA-seq（或芯片），免疫或基质浸润在组间可能不同，例如模型 vs 给药 vs 对照。MCP-counter 分数用于跨样本比较同一种细胞（人和小鼠）；CIBERSORT 给出样本内 22 种人免疫亚群的比例。

## 13_targets · 多证据融合候选靶点排序（假设非验证）

### [机器学习筛诊断标志基因（LASSO、随机森林、SVM-RFE）与 ROC](bulk_ml_biomarkers/card.zh.yaml) · `bulk_ml_biomarkers` · contract

两组、每组至少 5 个（最好 15 个以上）样本，已有差异基因列表，想把列表缩到几个能区分两组的基因（即"LASSO + 随机森林 + SVM-RFE 取交集再画 ROC"），作为到独立队列里验证的候选。

### [多证据融合候选靶点优先级排序](target_prioritization/card.zh.yaml) · `target_prioritization` · verified

将基于生物学重复算出的差异表达表与显式声明的外部证据权重结合，用于生成假说性的候选靶点排序。

## 14_survival · 临床生存、事件时间与预后建模

### [生存分析（KM 曲线、log-rank、Cox 回归）](survival_cox_km/card.zh.yaml) · `survival_cox_km` · verified

看基因表达或分组和病人生存时间的关系：Cox 回归给每个基因一个风险比（HR），可以同时校正年龄、分期等临床因素。

![survival_cox_km](survival_cox_km/preview.png)

森林图：HR > 1（红）= 风险基因，HR < 1（蓝）= 保护基因，灰色不显著；横轴是对数刻度。

### [预后基因签名（LASSO-Cox 风险评分、时间依赖 ROC、列线图）](bulk_prognostic_model/card.zh.yaml) · `bulk_prognostic_model` · contract

有每个病人随访时间和结局事件的队列（TCGA、带生存信息的 GEO），以及候选基因（genes=[...] 或 survival_cox_km 的单因素 Cox 表），想得到少数基因的风险评分，把病人分成高低风险，用时间依赖 AUC 检验，再与临床变量合成列线图。

## 15_spatial_genes · 空间可变基因检测

### [非参数空间可变基因检测（SPARK-X）](spatial_svg_sparkx/card.zh.yaml) · `spatial_svg_sparkx` · verified

在 Visium、Visium HD、Xenium、CosMx 或 Stereo-seq 玻片中以 `O(N)` 复杂度高效识别真实空间可变基因（SVG），区分真正的空间表达模式与高方差但空间随机分布的 HVG，并支持可选校正空间区域或文库大小协变量。

## 16_subtyping · 分子分型：共识聚类与模板预测

### [共识聚类分子分型与最近模板预测（NTP）](subtype_consensus_ntp/card.zh.yaml) · `subtype_consensus_ntp` · verified

通过基于自助法的共识聚类与 PAC 最优 K 选择（Wilkerson & Hayes 2010）发现稳健分子分型，并通过置换校准的最近模板预测（NTP，Hoshida 2010）将分型标签迁移到跨队列或跨平台的独立验证样本。

## 17_phenotype_link · 批量表型或临床结局关联单细胞亚群

### [批量表型关联单细胞亚群识别（Scissor）](scissor_phenotype_cells/card.zh.yaml) · `scissor_phenotype_cells` · verified

将单细胞转录组与 bulk RNA-seq 临床表型（二分类响应、连续表型或 Cox 生存结局）通过网络正则化稀疏回归及置换检验可靠性评估进行整合，识别与表型正相关或负相关的单细胞亚群（Scissor+ 与 Scissor- 细胞）。

## 18_multigroup · 三组设计（对照 / 模型 / 给药）：挽救率、秩秩重叠、表达模式

### [对照 / 模型 / 给药三组挽救分析（挽救率、RRHO2、Mfuzz 模式）](bulk_multigroup_rescue/card.zh.yaml) · `bulk_multigroup_rescue` · verified

bulk RNA-seq 有正常对照、未处理的疾病模型和给药模型（如 NC / Model / Drug）时：药物逆转了哪些疾病基因、逆转多少、整个排序签名是否方向相反，以及差异基因沿哪些表达形状变化（升高后回落、升高后保持……）。

## 19_network · 蛋白互作网络与枢纽基因

### [STRING 蛋白互作网络与枢纽基因（STRINGdb + igraph）](ppi_stringdb_hubs/card.zh.yaml) · `ppi_stringdb_hubs` · verified

一份差异基因列表（bulk、伪 bulk 或蛋白组；人、小鼠或大鼠），其产物可能协同作用时：画出它们之间的 STRING 网络，并把连接最多的基因（hub）作为后续验证候选，即常见的“PPI + hub 基因”图。

### [加权基因共表达网络模块与模块-性状关联（WGCNA）](bulk_wgcna/card.zh.yaml) · `bulk_wgcna` · verified

至少 15 个 bulk 样本（最好 20 个以上），带表型或多个处理组时，用它把几千个基因分成共表达模块，把每个模块的特征基因（eigengene）和性状做相关，并挑出与性状相关模块里的 hub 基因。

## 23_multiomics · 多组学与多模态整合

### [跨组学差异方向一致性与相关性分析](multiomics_concordance/card.zh.yaml) · `multiomics_concordance` · verified

比较来自同一实验对比的两层组学（如转录组 RNA 与蛋白组）基于生物学重复算出的特征级差异表达表。

### [多因子分析（FactoMineR MFA + RV 检验）](multiomics_joint_pca/card.zh.yaml) · `multiomics_joint_pca` · verified

具有完整对数尺度测定、跨越两个或更多组学层且生物学样本相互匹配的联合降维分析。

## 24_docking · 分子对接与基于结构的虚拟筛选

### [对接前 ADMET 理化性质分析与 PAINS/Brenk 结构警戒过滤](admet_pains_filter/card.zh.yaml) · `admet_pains_filter` · verified

在分子对接或实验验证前从 SMILES 预筛选小分子候选物：脱盐、规范化 SMILES、计算 Lipinski 五规则（Rule-of-5）、Veber、QED 与 CNS MPO 成药性评分，并通过 RDKit PAINS 与 Brenk 过滤器标记高频假阳性化合物。

### [固定随机种子的 AutoDock Vina / smina 口袋分子对接](vina_structure_docking/card.zh.yaml) · `vina_structure_docking` · contract

对已完成质子化准备的小分子配体与受体 PDBQT 结构，在显式指定的三维结合口袋盒子内执行分子对接打分。
