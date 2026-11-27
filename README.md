# BioFlow · 课题驱动的生信分析工作台

输入一个研究课题，输出标准化、专业的分析结果和研究方向。Claude、Codex、Antigravity/Gemini 共用同一套规则（`AGENTS.md`），在 Google Colab 上运行。

## 工作流程

1. **课题拆解**：查文献、找 GEO 公共数据，生成 `analysis_plan.md`，你确认后再分析。
2. **选方法**：从 `methods/catalog.yaml` 的方法卡片里选（每张卡写明何时用、何时不能用、出处和代码）。
3. **分析**：计算和作图分开，所有图统一走 `bioflow.style`。
4. **报告**：按 `templates/report.md` 输出统一结构的报告。
5. **进化**：新文献、新方法按 `skills/method-card-ingest` 拆成卡片入库。

## 快速开始（Colab）

打开 `notebooks/00_setup_and_intake.ipynb`，从上到下运行。命令行用法：

```bash
pip install -e ".[sc,spatial]"
python -m bioflow intake "Hepatic ischemia-reperfusion injury" \
  --query '("ischemia reperfusion" OR "ischemia-reperfusion") AND (liver OR hepatic)' \
  --require liver hepat
python -m bioflow methods --modality spatial      # 查方法卡片
python -m bioflow build-catalog                   # 校验卡片并重建索引
```

## 目录

| 路径 | 作用 |
| --- | --- |
| `AGENTS.md` | 所有 agent 的唯一规则文件；`CLAUDE.md`、`GEMINI.md` 只指向它 |
| `skills/` | 纯 Markdown 操作规程：课题拆解、方法入库、报告撰写 |
| `methods/cards/<槽位>/` | 方法卡片（YAML），`methods/catalog.yaml` 为自动索引 |
| `style/style_lock.json` | 唯一定义字体、配色、导出格式的地方 |
| `bioflow/` | Python 包：intake、literature、datasets、methods、style、project、cli |
| `templates/` | 分析方案和报告模板 |
| `notebooks/` | Colab 入口 |
| `tests/` | `python -m pytest -q` |

## 方法卡片等级

- **T0**：只有概念
- **T1**：代码和文档已核验，但还没在本仓库实跑
- **T2**：已在本仓库端到端跑通（附 notebook）

设计思路借鉴了 Cortex（跨 agent 路由、方法卡片、审美锁），针对 Colab 和课题驱动的用法做了精简。
