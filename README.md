# BioFlow · 课题驱动的生信分析工作台

输入一个研究课题，输出标准化、专业的分析结果和研究方向。Claude、Codex、Antigravity/Gemini 共用同一套规则（`AGENTS.md`），在 Google Colab 上运行。

## 工作流程

1. **课题拆解**：查文献、找 GEO 公共数据，生成 `plan.md`，你确认后再分析。
2. **选方法**：从 `methods/` 的方法卡片里选（每张卡写明何时用、何时不能用、出处，代码在 `run.py`）。
3. **分析**：`bioflow.methods.run()` 运行前自动检查输入是否满足卡片要求；计算结果写入结果表，作图数据单独存成 `plot_data.csv`。
4. **出图**：只从 plot_data 作图；`layout()` 按期刊尺寸自动排组图、加面板字母；每个课题有 `palette_lock.json` 锁定亚群配色；保存时自动检查字号、文字重叠、配色、灰度可分辨性，超过 1.5 万个点自动栅格化。
5. **报告**：自动核对三件事：数字都能在结果表里找到、上调下调和 log2FC 符号一致、统计检验没有把细胞数当样本数。
6. **进化**：新方法拆成卡片入库；项目结束后你确认的经验写进 `LESSONS.md`，下次开工先读。

## 快速开始（Colab）

打开 `notebooks/00_setup_and_intake.ipynb`，从上到下运行。命令行：

```bash
pip install -e ".[sc,spatial]"   # Colab：加 -c 约束保留自带的 pandas/numpy，见 notebook
python -m bioflow intake "Hepatic ischemia-reperfusion injury" \
  --query '("ischemia reperfusion" OR "ischemia-reperfusion") AND (liver OR hepatic)' \
  --require liver hepat
python -m bioflow methods --modality spatial     # 查方法卡片（* 为默认）
python -m bioflow methods --check                # 校验所有卡片
python -m bioflow report projects/<课题> --check  # 核对报告数字
```

## 项目笔记本

每个课题目录里有三个纯文本文件，所有 agent 共用，也可以直接手改：

| 文件 | 内容 |
| --- | --- |
| `datasets.yaml` | 数据集台账：编号、类型、物种、样本数、设计、用途、状态（候选/已下载/分析中/已完成/排除）、备注 |
| `progress.md` | 每个数据集一张步骤表（00 数据 … 10 报告）和运行日志；`methods.run(..., dataset="GSE…")` 跑完一步自动打勾 |
| `todo.md` | 待办，`- [ ] 内容  @截止日期  !重要` |

打开可视化界面（课题总览、进度矩阵/看板、数据集台账、待办、最新图表）：macOS 双击 `打开项目笔记本.command`，Windows 双击 `打开项目笔记本.bat`，或运行：

```bash
python -m bioflow notebook            # http://127.0.0.1:8765 ，文件一变页面几秒内自动刷新
python -m bioflow notebook --export 快照.html   # 单文件只读快照，可发到手机
python -m bioflow note todo <课题目录> "下载 GSE216189 原始矩阵" --due 2026-12-01
python -m bioflow note step <课题目录> GSE216189 00 done --note "8 个样本"
```

课题页中栏顶部有「问 Antigravity」对话框：在 BioFlow 仓库里调用 Antigravity CLI（`agy`，用 Google 账号登录，不要 API Key），自动带上当前课题，流式显示回复和它用的工具，同一课题接着上次对话（「新对话」重开），记录在 `<课题>/agent/chat.jsonl`。需要批准的写入操作网页里不批准，页面会提示到 Antigravity 桌面端或 `agy --conversation <id>` 里批准。没装 agy 时对话框会说怎么装；装在别处可设 `BIOFLOW_AGY=路径`，换模型设 `BIOFLOW_AGY_MODEL`。`--readonly` 模式下不能对话。

你在页面上的每次保存（待办、步骤状态、数据集、方案方法、决策、新建小课题）都记进大项目的 `edits.jsonl`：时间、课题、哪一项、改前、改后。页面上“修改记录”能看到，agent 开工前运行 `python -m bioflow edits <项目>` 读上次以来的修改。

分析完成后写论文：课题页“论文”→“从报告起草论文”生成 v001；在论文页选中文字或整段写批注，点“让 AI 按批注修改”，再对任意 agent 说“按批注改论文 <课题>”（规程 `skills/paper.md`）。每一版都保留，可对比上一版，批注有已处理/不改/待处理状态和 AI 的回复。命令行：`python -m bioflow paper draft|comments|save|check|export <课题>`。

Colab 跑完后用 `python -m bioflow note sync <解压目录>` 取回结果：进度按时间合并，你本地的待办不会被覆盖。

## 目录

| 路径 | 作用 |
| --- | --- |
| `AGENTS.md` | 所有 agent 的唯一规则；`CLAUDE.md`、`GEMINI.md` 只指向它 |
| `LESSONS.md` | 你确认过的经验，agent 开工先读 |
| `skills/` | 操作规程：`intake.md`、`figures.md`、`report.md`、`learn.md`（含文献追踪）、`colab.md` |
| `learn/` | 文献追踪：`watch.yaml` 追踪主题，`inbox/` 待审核的卡片和经验，`digests/` 每次筛选记录 |
| `methods/<方法>/` | `card.yaml` 元信息 + `run.py` 代码 |
| `style.json` | 唯一定义字体、字号、线宽、配色、版式、导出格式的地方（当前 1.0 版，改动记在 changelog） |
| `bioflow/` | `search` · `project` · `methods` · `figures` · `plots`（7 种标准图）· `report` · `toydata` · `cli` |
| `notebooks/` | `00` 安装和课题拆解，`01` 在 Colab 上验证单细胞和空转流程 |
| `tests/` | `python -m pytest -q` |

方法卡片状态：`draft` 只有想法；`contract` 已按官方 API 写好 run.py 但未实跑；`verified` 已在合成数据上跑通并找回预设答案（见 `tests/test_methods.py`）。目前 16 张 verified，每张都配了基准用例（玩具数据 + 陷阱数据，`python -m bioflow bench`，结果在 `methods/<id>/scores.json`，笔记本知识库里显示“基准 x/y”）。

课题目录放在工具仓外面：`$BIOFLOW_PROJECTS`，Colab 上默认是 `MyDrive/bioflow_projects`。

## 本地安装（macOS / Windows）

| 系统 | 初始化环境 | 打开项目笔记本 | Drive 课题目录 |
| --- | --- | --- | --- |
| **macOS** | `git clone https://github.com/foldenpaper/bioflow.git && cd bioflow && python3 -m venv .venv && .venv/bin/pip install -e .` | 双击 `打开项目笔记本.command` | 自动识别 `~/Library/CloudStorage/GoogleDrive-*/.../bioflow_projects` |
| **Windows** | 装好 Git、Python 3.12 与 Google Drive 桌面版后，在 PowerShell 运行：`git clone https://github.com/foldenpaper/bioflow.git; cd bioflow; python -m venv .venv; .venv\Scripts\pip install -e .` | 双击 `打开项目笔记本.bat`（或 `.venv\Scripts\python -m bioflow notebook`） | 自动扫描盘符下的 `My Drive\bioflow_projects` / `我的云端硬盘\bioflow_projects`（也可加 `--base` 或设 `$BIOFLOW_PROJECTS`） |

若要在本地直接操控或监控 Colab，需另装 `google-colab-cli`（如 `uv tool install google-colab-cli`）并执行一次 `colab sessions` 完成 Google 账号授权。

若需把百度网盘的旧数据或大文件 **0 本地流量**直拉到 Google Drive（经由 Colab CPU 中转），可使用 `python -m bioflow baidu check|setup|ls|pull`，详见 `skills/baidu.md`。

若要把之前做好的不规则旧项目（本地 R/Seurat/bulk 结果等）兼容接管进 BioFlow，由 AI 直接按 `skills/import.md` 精选主图、结果表与 `.md` 笔记并生成 `import_manifest.json` 即可接通报告核查与论文批注（大文件保留外部/百度网盘指针）。

R 方法预留了 `run.R` 位置，运行器暂未实现。

设计借鉴 Cortex（跨 agent 路由、方法卡片、审美锁、出图审计），针对 Colab 和课题驱动的用法做了精简。
