# BioFlow · 课题驱动的生信分析工作台

输入一个研究课题，输出标准化、专业的分析结果和研究方向。Claude、Codex、Antigravity/Gemini 共用同一套规则（`AGENTS.md`），在 Google Colab 上运行。

## 工作流程

1. **课题拆解**：查文献、找 GEO 公共数据，生成 `plan.md`，你确认后再分析。
2. **选方法**：从 `methods/` 的方法卡片里选（每张卡写明何时用、何时不能用、出处和代码）。
3. **分析**：计算和作图分开。
4. **出图**：统一走 `bioflow.figures`，保存时自动检查字号、文字重叠、配色、灰度可分辨性。
5. **报告**：按模板输出，自动核对文中每个数字都能在结果表里找到。
6. **进化**：新方法拆成卡片入库；项目结束后你确认的经验写进 `LESSONS.md`，下次开工先读。

## 快速开始（Colab）

打开 `notebooks/00_setup_and_intake.ipynb`，从上到下运行。命令行：

```bash
pip install -e ".[sc,spatial]"
python -m bioflow intake "Hepatic ischemia-reperfusion injury" \
  --query '("ischemia reperfusion" OR "ischemia-reperfusion") AND (liver OR hepatic)' \
  --require liver hepat
python -m bioflow methods --modality spatial     # 查方法卡片（* 为默认）
python -m bioflow methods --check                # 校验所有卡片
python -m bioflow report projects/<课题> --check  # 核对报告数字
```

## 目录

| 路径 | 作用 |
| --- | --- |
| `AGENTS.md` | 所有 agent 的唯一规则；`CLAUDE.md`、`GEMINI.md` 只指向它 |
| `LESSONS.md` | 你确认过的经验，agent 开工先读 |
| `skills/` | 三份操作规程：`intake.md`、`report.md`、`learn.md` |
| `methods/` | 每个方法一个 YAML 卡片 |
| `style.json` | 唯一定义字体、配色、导出格式的地方 |
| `bioflow/` | `search` · `project` · `methods` · `figures` · `report` · `cli` |
| `notebooks/` | Colab 入口 |
| `tests/` | `python -m pytest -q` |

方法卡片等级：T0 只有概念，T1 代码和文档已核验但未在本仓库实跑，T2 已在本仓库跑通。

设计借鉴 Cortex（跨 agent 路由、方法卡片、审美锁、出图审计），针对 Colab 和课题驱动的用法做了精简。
