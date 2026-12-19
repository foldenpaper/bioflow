# BioFlow · 课题驱动的生信分析工作台

你说一个研究问题，它查文献、挑公共数据、按方法卡跑分析、出图、写报告，并在交给你之前自己审一遍。
Claude、Codex、Antigravity 共用 [AGENTS.md](AGENTS.md)。Colab 分析默认使用 Google Drive，指定 SSH 时使用百度网盘，两盘由独立 Colab 按课题增量同步。

## 日常怎么用（Antigravity 桌面端）

在 Antigravity 里打开 `~/code/bioflow`，新建对话，直接说问题。装了 BioFlow 插件（`python -m bioflow install-agent`，见 [docs/harness.md](docs/harness.md)）
之后，对话一开始 agent 就拿到各项目的进度快照，旁边是「BioFlow 驾驶舱」侧栏。你只需要在这 5 个地方出手：

| 步骤 | 你做什么 | agent 和 BioFlow 做什么 |
| --- | --- | --- |
| 1 提问 | 说一句课题，例如「肝缺血再灌注损伤里巨噬细胞的作用」 | 查 PubMed 和 GEO，给数据集打分，写出 `plan.md` 和 `plan.yaml` |
| 2 确认方案 | 点开 `plan.yaml` 看方案，回复「可以」 | 这是开跑前唯一必须的确认 |
| 3 回答决策 | 只在驾驶舱出现「需要你决定」时点一个选项 | 其余判断按规则自动做，记在 `decisions.yaml` |
| 4 看图 | 点开图片看；不满意就批注或说「改图」 | 出图前查统计（重复数、批次、多重校正），只从作图数据重画 |
| 5 要报告 | 说「出报告」 | 起草 `report.md`，核对数字、上下调方向和统计单位，导出 docx |

每次回答后插件会自动审稿（`bioflow review`），说错的数字、没真跑却说跑了、不存在的文件或引用，会被拦下来改。

## 你只需要记两个检查命令

```bash
python -m bioflow review <课题>   # 这个课题的结果能不能交：统计、图、报告、引用、待选决策，一张清单
python -m bioflow dev doctor      # 工具和环境有没有问题：依赖、方法卡、基准、项目结构
```

「做完」只认 `review`：把关、结果质量、图、报告、引用都是它的检查项。agent 只用九个动词（`python -m bioflow` 列出：status、plan、run、decide、review、report、origin、learn、colab）；维护命令在 `python -m bioflow dev`。

## 在计算前查看执行清单

```bash
python -m bioflow run <课题> --dry-run
python -m bioflow run <课题> --only <数据集或对比ID> --dry-run --json
```

预览只读取方案、已有决策和方法卡，不加载分析数据，也不写入运行记录。清单会标明方法来自方案、默认值还是已确认的决策。草稿可以预览，未通过运行检查时命令返回非零状态。指定父数据集会选中它的所有对比，拼错任何一个 ID 都会中止。

运行后可用 `python -m bioflow origin show <课题>` 查看 `execution_audit`。用 `python -m bioflow review <课题> --step run` 检查实际调用，缺失、失败、计划外调用和方法代码不一致都会阻止通过，有明确原因的跳过会给出提示。
新版运行记录还保存步骤日志的 SHA-256。审查时如果发现日志缺失或内容改变，请从同一次运行恢复原始 `steps.jsonl`，或重新运行受影响的数据集。

## 东西放在哪

| 位置 | 是什么 |
| --- | --- |
| `MyDrive/bioflow_projects/<课题>/` | 你的课题：`plan.yaml`、`datasets.yaml`、`progress.md`、`todo.md`、`decisions.yaml`、`results/`、`report/` |
| `AGENTS.md` | 所有 agent 的规则；`CLAUDE.md`、`GEMINI.md` 只指向它 |
| `LESSONS.md` | 你确认过的经验，agent 开工先读 |
| `skills/` | 各步骤的操作规程（立项、作图、报告、论文、Colab、百度网盘、导入旧项目、文献追踪） |
| `methods/<方法>/` | 方法卡：何时用、何时不能用、出处、代码、基准分数 |
| `style.json` | 字体、字号、配色的唯一来源，改它要你同意 |
| [docs/map.md](docs/map.md) | 每个模块在哪、管什么 |

## 安装

| 系统 | 一次性安装 | Drive 课题目录 |
| --- | --- | --- |
| macOS | `git clone https://github.com/foldenpaper/bioflow.git ~/code/bioflow && cd ~/code/bioflow && python3 -m venv .venv && .venv/bin/pip install -e ".[sc,paper]"` | 自动找 `~/Library/CloudStorage/GoogleDrive-*/.../bioflow_projects` |
| Windows | 装好 Git、Python 3.12、Google Drive 桌面版后：`git clone https://github.com/foldenpaper/bioflow.git; cd bioflow; python -m venv .venv; .venv\Scripts\pip install -e ".[sc,paper]"` | 自动找 `My Drive\bioflow_projects` 或 `我的云端硬盘\bioflow_projects` |

装好后接进 Antigravity（桌面端、IDE、`agy` 命令行共用）：`.venv/bin/python -m bioflow install-agent`，再完全退出并重开 Antigravity。以后 `git pull` 后插件有变化就再跑一次。

代码不要放进 Google Drive（Drive 同步会弄坏 `.git`）。更新：`git pull`。
要从本机驱动 Colab，另装 `google-colab-cli`（`uv tool install google-colab-cli`），运行一次 `colab sessions` 登录（见 `skills/colab.md`）。

## 其他入口

- **网页笔记本**：`python -m bioflow notebook`（http://127.0.0.1:8765），或双击 `打开项目笔记本.command` / `.bat`。
  日常以 Antigravity 驾驶舱为主；网页版用来在手机上看（`--tailscale`）、写论文批注、采纳文献追踪的建议。
- **论文**：报告之后 `python -m bioflow paper draft <课题>`，在网页笔记本里批注，再让 agent 按批注改（`skills/paper.md`）。
- **导入旧项目**：让 agent 按 `skills/import.md` 接管以前用 R/Seurat 等做的结果。
- **SSH 与百度网盘** 用 `python -m bioflow run ssh --find "关键词"` 查课题，`python -m bioflow run ssh --check` 查隔离环境。
- **跨盘同步** 用 `python -m bioflow colab sync --status` 查看队列。独立 Colab 默认只预览，执行、定时和冲突处理见 [双盘工作流](skills/cloud.md)。[旧版百度单向导入](skills/baidu.md)保留兼容。
- **测试**：`pip install -e ".[dev,sc,paper,multiomics]"` 后 `python -m pytest -q`；Linux 需要 `fonts-liberation` 字体。

R 方法：方法卡写 `language: r` 和 `run.R`（`run(X, obs, var, params)` 返回结果表、新的 obs 列），`bioflow.methods.run` 用 Rscript 跑它；需要装 R 和 Matrix、jsonlite 两个包。
