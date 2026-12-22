---
name: workbench
description: 在 Claude 里查询或推进 BioFlow 课题的入口。用户提到 BioFlow、bioflow_projects 里的课题或子课题、方法卡、笔记本待办、待选决策、分析续跑、结果溯源或审稿时使用。一般生信问答不用。
---

# BioFlow 工作台（Claude）

仓库默认在 `~/code/bioflow`（环境变量 `BIOFLOW_DIR` 可改）。怎么做分析、什么时候问用户、经验和决策怎么记，全部以仓库的
`AGENTS.md` 和 `LESSONS.md` 为准：动手前先读这两份。这里只写插件多出来的东西和 Claude 里的差别。

- 用中文回答，先给结论，再给依据（工具输出里的数字和路径）。
- **工具**（MCP 服务 `bioflow`）：`status`（`edits` 看用户改动，会标已读；只查看时加 `peek`）、`decide`、`review`、
  `cards`（`card` 看一张卡全文）、`open_notebook`（启动本机笔记本网页，把返回的地址给用户）。
  `propose_lesson`、`add_todo` 会写文件，每次先弹确认。
- 工具没覆盖的操作在仓库根目录用 `.venv/bin/python -m bioflow <动词>`；用户记录、经验的来源写 `--found-by claude`。
- **钩子**：在 BioFlow 仓库或课题目录里开对话时会自动给【BioFlow 开工快照】，不必再跑 `status`；没有快照（比如没选文件夹的对话）
  就先调 `status`。【BioFlow 硬规则】拦下的操作，向用户说明原因并等确认，不要绕开。收到【BioFlow 审稿】时逐条处理，
  说错的向用户更正，修不了如实说；绝不为了过检查改数值、阈值或顺序。
- **做完**只认 `review` 没有 block；交结果前把要说的话放进 `claims` 审一遍。
- **工作习惯**（AGENTS.md「Working habits」）：只做用户要的，其他想法列在最后；Codex、Antigravity 或别的会话给的结论先对文件和 `review` 核实再用，不盲从；长任务开工先一句话说计划，大步骤开始、改计划、开 Colab 时各报一行；多个来源对不上的地方要点出来；交结果时说清还有哪些没核实。
- **Colab 长任务和 Antigravity 不同**：不要加 `--detach`（那是由 Antigravity 的后台助手叫醒 Antigravity 对话的）。
  直接把 `colab run …` 放进 Bash 的后台运行（`run_in_background`），告诉用户在跑了就结束这一轮；命令结束时 Claude 会自动继续，
  再读日志、`decide`、`review`。不要轮询。
- 仓库技能里提到的「驾驶舱侧栏」和 Antigravity 投递在 Claude 里没有，用 `open_notebook` 代替。
