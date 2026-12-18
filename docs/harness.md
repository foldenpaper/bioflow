# BioFlow 作为 harness

BioFlow 不自己造 agent 循环：引擎用 Antigravity（Orchestrator：Neon 规划 + Hydrogen 执行，用 Google AI 订阅登录），
BioFlow 把自己的规则、技能、工具、记忆、审批和界面接到引擎的标准接口上（插件、MCP、钩子、子 agent）。
这些东西原来在单独的 my-harness 仓库，2026-12-08（BioFlow 0.57.0）整体搬进本仓库的 `harness/`。

## 安装、更新、检查

```bash
cd ~/code/bioflow && git pull
.venv/bin/python -m bioflow install-agent          # 安装或更新（重复运行安全，改动的 JSON 都先备份）
.venv/bin/python -m bioflow install-agent --check  # 只看：agy 加载了哪些插件、MCP、技能、模型
.venv/bin/python -m bioflow install-agent --uninstall
```

装完完全退出 Antigravity（macOS `Cmd+Q`；Windows 在系统托盘右键完全退出）再打开。桌面 App、IDE 和 `agy` 命令行都从 `~/.gemini/config/plugins/bioflow/`（Windows 下会自动生成 `.venv\Scripts\python.exe -X utf8` 配置）读，装一次都能用。插件的运行记录（工具日志、对话状态、投递箱）在 `~/.gemini/bioflow/`；以前 my-harness 留下的
`~/.gemini/my-harness/` 会在第一次安装时搬过来（Windows 若被运行中的旧后台助手占用，会先复制并提示重启后删除旧目录）。

其他会说 MCP 的 harness（Claude Code、Codex …）可以直接用 `python -m bioflow mcp` 当 stdio MCP 服务。

## Claude Code 插件（`harness/claude/`）

和 Antigravity 插件共用同一份技能（`skills/*.md`）、MCP 服务和硬规则逻辑（`harness/antigravity/scripts/`），
`harness/claude/src/` 里只有 Claude 专用的部分：清单、`/bioflow:*` 命令、`bioflow-core` 入口技能、钩子配置和适配层
`claude_hooks.py`（把 Claude Code 的事件翻成 `bioflow_hooks` 的格式）。生成物不进 git，每台机器装前先构建：

```bash
cd ~/code/bioflow && git pull
python3 harness/claude/build.py                    # → harness/claude/plugin/ 和 harness/claude/dist/bioflow-skills.zip
claude plugin marketplace add ~/code/bioflow       # 第一次
claude plugin install bioflow@bioflow              # 第一次
claude plugin marketplace update bioflow && claude plugin update bioflow@bioflow   # 以后每次构建后
```

- 带的东西：17 个技能（组学、流程、作图、报告、`bioinfo-plot-atlas`、`bioflow-core`）；命令 `/bioflow:status|plan|run|decide|review|report`；
  MCP 服务 `bioflow`；两个钩子：开工快照（SessionStart）和硬规则（PreToolUse：Bash、Write、Edit、MultiEdit、NotebookEdit；
  要问的弹确认，`--transfer upload` 直接拒绝）。每轮自动 `review` 和工具日志没装，用 `/bioflow:review`。
- 插件靠 `plugin/bioflow_dir.txt`（构建时写入仓库绝对路径）找仓库和 `.venv`；状态写在 `~/.claude/bioflow/`。
- Claude 应用：Plugins → Add → Upload plugin，选 `dist/bioflow-skills.zip`（插件名 `bioflow-skills`，只有技能；
  应用里没有本机仓库，命令、MCP、钩子都用不了）。
- 改了 `skills/*.md` 或 `harness/claude/src/` 要重新构建并 `plugin update`；测试 `python -m pytest -q tests/harness/test_claude_plugin.py`。
- Windows：钩子和 MCP 用 `python3` 启动，没有 `python3` 命令时先装 Python 3 或建一个同名别名。

## 12 个部件和 BioFlow 的对应

| 部件 | BioFlow 里的东西 |
| --- | --- |
| 引擎 + 循环 | Antigravity（不自己造） |
| 工具 | `bioflow` 命令行的九个动词（status、plan、run、decide、review、report、origin、learn、colab）→ `harness/antigravity/scripts/bioflow_mcp.py`（MCP：status、decide、review、cards + 两个先问的写入工具） |
| 规则 / 上下文 | `AGENTS.md`、`LESSONS.md`、插件 `rules/AGENTS.md` |
| 记忆 | 文件本身：`LESSONS.md`、`decisions.yaml`、`progress.md`/`todo.md`、运行记录、`learn/inbox/`；检索和每周复盘交给引擎（0.61.0 删了 SQLite 索引和 dream） |
| 技能 / 流程 | `skills/*.md`：分析按组学打包（omics_bulk / single_cell / spatial / prot_metab / multiomics，大卡→小卡），通用流程另有几份；安装时同步进插件 |
| 安全 / 审批 | 决策 auto/notify/ask、PreToolUse 硬规则钩子、写入工具先问；「做完」只认 `review`（gate 等是它的检查项） |
| 子 agent / 重试 | 交给引擎（0.61.0 删了审稿子 agent 和 reflect 自动重试；结果质量检查留在 `review`） |
| 状态 / 续跑 | `plan.yaml`、`results/runs/`（provenance）、钩子的对话状态 |
| 远程执行 | `colab_monitor run --detach` + sidecar 跑完叫醒对话 |
| 评测 / 观测 | 方法卡 `bench`、`review`、工具日志、出处（origin） |
| 入口 / 界面 | 驾驶舱侧栏、文件查看器、网页笔记本 |
| 打包 / 分发 | `python -m bioflow install-agent` |

## 升级路线

每一步是一个 PR：升版本号、有测试、有一条"做完标准"。

| 步 | 做什么 | 做完标准 | 状态 |
| --- | --- | --- | --- |
| H1 搬家 | my-harness 的插件、测试、安装脚本搬进 BioFlow；`install-agent`、`mcp` 两个命令；记录目录改到 `~/.gemini/bioflow/` | 新 Mac 上 `install-agent` 一条命令装好，不需要 my-harness | 0.57.0 |
| H2 写入工具 + 硬拦截 | `plan`、`method`、本地轻量 `run`、`decisions --resolve`、`note step` 做成先问的工具；硬规则钩子覆盖所有写入工具 | 故意改 `style.json` 被拦并说明原因 | 待做 |
| H3 任务循环 | `bioflow agent <项目>`：读 todo/progress/decisions，每步写回，对话 id 记进项目；Stop 钩子 gate/报告不过不准说完成 | 玩具项目中途打断一次，续跑到报告 | 待做 |
| H4 Colab 成为工具 | `colab_monitor run` 包成需批准的工具，跑完自动 `note sync`；永不自动停机 | 一次全量 PyDESeq2 只点一次批准 | 待做 |
| H5 子 agent 分工 | 规划、分析、审稿、写作各一个 agent 文件，各自限定工具 | 报告每条结论有审稿人签过，引用过 `refs check` | 待做 |
| H6 agent 考题 | 仿方法卡 `bench`：玩具项目 + 标准答案 + 陷阱题（批次混杂、伪重复、编造引用），每次升级跑分 | 陷阱题全被拦下或主动提问 | 待做 |
| H7 入口 | 网页笔记本上"交给 agent"，手机可用 | 手机派活，回来在项目页看到结果和待决策 | 待做 |
| H8 打包发布 | `pip install` + `install-agent`；Claude Code / Codex 适配层 | 新 Mac 两条命令装好并通过 H6 | Claude Code 插件 0.71.0；其余待做 |

my-harness 时期的迭代记录：[harness/roadmap_my_harness.md](harness/roadmap_my_harness.md)、[harness/history_v0.md](harness/history_v0.md)。

## 改插件时

- 插件源码只在 `harness/antigravity/`；技能只改 `skills/*.md`（插件里的 `skills/` 是安装时生成的副本，不进 git）。
- 全局生信绘图规范插件（`bioinfo-conventions` 及 `bioinfo-plot-atlas` 按需图谱技能）同步归档在 `harness/bioinfo-conventions/`，便于跨 Mac / Windows 同步。
- 新加 MCP 工具时，同时把名字加进 `bioflow/agent_install.py` 的 `READ_TOOLS` 或 `WRITE_TOOLS`（`tests/test_agent_install.py` 会检查）。
- 测试：`python -m pytest -q tests/harness tests/test_agent_install.py`；在浏览器里预览视图：`python3 tests/harness/view_host.py`。
- 改完在 Mac 上重新 `install-agent`，并重开 Antigravity。
