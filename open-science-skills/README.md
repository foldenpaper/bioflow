# Open-Science skills（第一批 5 个）

给 Open-Science 用的独立 skill，不依赖 BioFlow 的命令行和仓库路径。原则：官方包、官方教程、官方函数，图也用包自己的函数画。

| skill | 管什么 |
| --- | --- |
| `bioflow-start` | 开始分析、总规则、转到哪个 skill |
| `bioflow-server` | 服务器上的环境、装包、搬数据 |
| `bioflow-single-cell` | 单细胞，11 个脚本 |
| `bioflow-bulk` | bulk 转录组，7 个脚本 |
| `bioflow-figures` | 出图、改图、拼图 |

导入：把 5 个文件夹分别打成 ZIP 在 Open-Science 里导入，或从 GitHub 导入这个分支。还没在 App 里实际导入试过。

旧卡片的逐张核对见 [AUDIT.zh.md](AUDIT.zh.md)。原来的 64 张卡片没有改动。

## 跑过什么（2026-12-25，云端 Linux，R 4.5.3，Python 3.12）

| 脚本 | 数据 | 结果 |
| --- | --- | --- |
| 单细胞 01、02、07、11 | 10x PBMC 3k（Seurat 和 Scanpy 教程用的数据；取自 cellxgene 仓库的副本并还原成计数，是已过滤的 2638 个细胞） | Seurat 得到 9 个群，与教程一致，可用教程的标签命名 |
| 单细胞 00 | 同上；另用 DropletUtils 自带的模拟数据测空液滴识别 | 通过，双胞 126 个（4.8 %） |
| 单细胞 01（Harmony）、03、04、11（harmonypy）、12 | Kang 2017 干扰素刺激 PBMC，harmony 包自带的 2000 个细胞，供体编号按 Seurat DE 教程给的来源对上（8 人配对） | ISG15、ISG20、CXCL10、IFIT 上调，R 和 Python 一致；细胞比例无显著变化 |
| 单细胞 05（CellChat 2.2.0.9001，提交 75253cd） | 单组：上面的 PBMC 3k；两组：Kang PBMC 对照和干扰素刺激。教程自带的人皮肤数据放在 figshare，这里连不上，所以没用 | 刺激后 CXCL10、CXCL11 → CXCR3 指向 CD8 T，对照组没有；同一种子重算，概率和 p 值完全一致。两组细胞类型不同（`liftCellChat`）的情况也跑通。harmony 自带数据只有 9015 个基因，1384 个配体受体基因里只含 320 个，数字只用来验证流程 |
| 单细胞 06 | tradeSeq 自带的 Paul 2015 数据，240 个基因 | 两条谱系，Irf8、Mpo 等走向与教程一致 |
| bulk 01、02 | DESeq2 自带的 pasilla 数据，设计 `~ type + condition` | DESeq2 1108 个（PyDESeq2 教程记 DESeq2 为 1086 个，前置过滤不同），edgeR 1153，limma 1138，后两者共有 1115 |
| bulk 04 | fgsea 自带的排序和 Reactome 基因集 | 通过 |
| bulk 05 | pasilla，40 个随机基因集加 1 个已知下调的 | 已知的那个排第一；随机集里有 1 个 FDR 0.025，属于预期内的假阳性 |
| bulk 06 | WGCNA 的 `simulateDatExpr` 模拟数据 | 3 个预设模块都找回 |
| bulk 07 | survival 自带的 lung 数据 | 通过 |

**没有跑过**，只对照教程和函数参数检查了写法：

- bulk 03（clusterProfiler）：依赖的 GO.db、org.Hs.eg.db 要从 bioconductor.org 下载，这里连不上。
- 单细胞 13（CellTypist）：模型服务器连不上。另外 celltypist 1.7.1 的 `train` 与新版 scikit-learn 不兼容，`annotate` 是否受影响没验证。
- 单细胞 12 的 CollecTRI / PROGENy 网络要联网下载，测试时用了一个小的自定义网络。
