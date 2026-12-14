---
name: bioinfo-plot-atlas
description: >-
  Canonical top-journal and official-package scientific plot paradigms and anti-pattern guardrails
  for bioinformatics and single-cell/spatial omics (trajectory/pseudotime, bifurcation fate heatmaps,
  dual-branch smoothers, and future module extensions). Activate whenever planning, selecting, or
  custom-drawing figures for bioinformatics analyses so plots stay immediately recognizable to reviewers.
---

# 生信科研绘图顶刊经典范式图谱（按需加载）

本技能是全局规则 `bioinfo-conventions/rules/AGENTS.md`（总纲）的按需细则库：平时不占用对话上下文，仅在规划、选型或定制绘制科研图表时加载对应模块的细则文档。

## 核心铁律

1. **官方计算 + 经典图式**：统计与建模由官方生信包完成；终图可在配色、字体与排版上按出版规范美化，但**必须保留领域顶刊（*Nature* / *Cell* / *Nature Immunology* / *Hepatology* 等）与官方包公认的经典视觉语法**。
2. **禁止自创非常规压缩图**：严禁在未获用户确认的情况下，将连续动态或分叉拓扑压缩为文献罕见的衍生图（例如用单一标量“达峰时间点”哑铃图替代连续表达热图/曲线，或将分叉多谱系强行折叠到单轴叠加交叉折线）。若确需尝试非标准探索图，必须先说明理由并征得用户同意。

## 分模块标准图式索引（按需阅读 `references/`）

| 分析模块 | 顶刊标准图式（优先选用） | 严禁自创反例 | 按需细则文档 |
| :--- | :--- | :--- | :--- |
| 单细胞拟时序与分叉命运（Trajectory / Pseudotime / Bifurcation） | ① 双分支命运热图（`Monocle` BEAM `Pre-branch` 居中向左右分支展开）或单轴拟时序瀑布热图（顶部附亚群色条）；② 多谱系主曲线嵌入图 + 代表基因双分支平滑曲线（`Slingshot + tradeSeq` / `Monocle`） | 一维“达峰时间点”点图/哑铃图；将分叉双谱系压到单轴 `[0, 1]` 叠加多条交叉程序折线 | [references/trajectory.md](references/trajectory.md) |

## 扩展维护约定

后续每沉淀一个新的生信分析模块（如 `cNMF` 基因程序、空间微环境、细胞通讯、转录因子调控网络等）：
1. 在 `references/<module>.md` 新建对应细则文档（控制在 1 页以内，写清「顶刊标准图式」「核心要素」「禁用反例」）；
2. 在上方索引表中追加 1 行指针，**切勿把具体模块细则堆回常驻 `AGENTS.md`**。
