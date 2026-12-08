# 迭代路线

每一轮只加一样东西，达到"做完标准"再进下一轮。2026-12-04 起 v1–v3 合并成一个 Antigravity 插件（`plugin/bioflow/`，`install.sh` 一次装好）。

| 版本 | 加什么 | 做完标准 | 状态 |
| --- | --- | --- | --- |
| v0 | `agy -p` 在 BioFlow 里跑，自动读 AGENTS.md，只放行 `python -m bioflow status` | 中文汇报 + `[v0] 结束: 成功`；答得出开工前要做什么；`git push` 被拦 | 2026-12-04 跑通 |
| v1 | `PostToolUse` 钩子记录每条命令（`~/.gemini/config/hooks.json`）；多放行几条只读命令（`edits --peek`、`git status/log/diff`） | 输出里列出这次用过的每个工具和时间 | 并入插件 |
| v2 | `bioflow_mcp.py`：把 status / decisions / gate / edits 做成 MCP 工具（`~/.gemini/config/mcp_config.json`，权限 `mcp(bioflow/*)`） | 问"有哪些待我选的决策"时它调用 bioflow 工具，不自己拼命令 | 并入插件 |
| v3 | 把 BioFlow 的 `skills/*.md` 做成技能（`SKILL.md` + name/description） | 问"怎么在 Colab 跑"时它自己读 colab 技能 | 并入插件 |
| v4 | `--conversation <id>` 续聊；`run_task.py` 每次读 todo.md / progress.md 只做一件事并写回 | 一个任务分两次跑完，第二次接着第一次做 | 待做 |
| v5 | （可选）Antigravity 连续失败两次或审重要代码时，调一次 `claude -p` | Claude 调用次数少且每次有原因 | 待做 |
| v6 | 反过来把笔记本放进 Antigravity 桌面端：插件视图（MCP App）显示课题/决策/待办，按钮把课题交给 agent；完整笔记本在内置浏览器打开（2026-12-04 用户选定，取代在笔记本网页里加对话框的 BioFlow PR #33） | 在桌面端点「交给 agent」，新对话里带着课题信息开工 | 已在 Mac 上用（2026-12-05） |
| A1 | 方案 A 第 1 期（2026-12-05 用户选定「对话为主线的原生工作台」）：开工快照、硬规则拦截、收尾自检三个钩子；笔记本视图改成侧栏「BioFlow 驾驶舱」（去掉整页版，加最近运行） | 新对话第一句就知道项目现状；改 style.json 会弹确认；新图检查没过时 agent 不会直接收工 | 2026-12-05 合并（PR #2）；收尾自检已被 A4 审稿取代 |
| A2 | 用户要「仿照 ClawsGo」（2026-12-05）：驾驶舱改成 ClawsGo 式时间线（任务气泡、步骤清单、工作过程、产出卡片、底部输入框），对话开始自动打开；文件查看器：图审查、plan.yaml 方案面板、decisions.yaml 决策面板（插件 0.4.0） | 在 Antigravity 里点开图/方案/决策文件就是专用界面 | PR #3，Mac 上已装；以后：图上圈注、report.md 预览、内联卡片 |
| A3 | sidecar 盯 Colab 运行，跑完或出现 ask 时用 agentapi 叫醒对话；/automation 每周文献追踪 + learn dream；收尾提议技能/经验进 learn/inbox | 不用守着 Colab；每周自动有文献和记忆审阅 | 盯 Colab 已做（2026-12-05，插件 0.7.0：BioFlow `colab_monitor run --detach` + `_runs/events.jsonl`，sidecar 每 30 秒看，叫醒开跑的对话，消息里让 agent 看待选决策）；每周自动化待做 |
| A4 | 统一审稿（2026-12-05）：BioFlow 的各项检查合成 `bioflow review`，加「说的 vs 做的」对账；收尾钩子每次回答后自动跑，驾驶舱审稿卡片（插件 0.5.0，PR #4，需要 BioFlow PR #34） | agent 说错数字、方向、说跑了没跑时自动被拦下更正 | Mac 上已装，待合并 |
| A5 | 每个产出带出处（2026-12-05）：文件查看器里图和结果表（.csv/.tsv）下面有「出处」五栏：当时的对话 · 可复现代码 · 执行日志 · 环境包版本 · 审稿结果。BioFlow `bioflow origin`（运行时存脚本副本），插件工具日志记命令开始时间、对话和 transcript，按运行开始时间和脚本名对上是哪个对话的哪条命令（插件 0.6.0，PR #4，需要 BioFlow PR #34） | 点开一张图就知道是哪次对话、哪段代码、什么环境做的，审稿说了什么 | 待装到 Mac |
| 以后 | 借 Hermes Agent 的点子：agent 自己总结新技能进 `learn/inbox/` 待审；手机聊天入口 | 待定 | 待做 |

参考：Antigravity 文档 https://antigravity.google/docs （headless、rules、permissions、hooks、mcp、skills 各页）。
