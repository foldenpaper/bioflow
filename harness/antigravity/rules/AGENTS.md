# BioFlow 插件规则（python -m bioflow install-agent 安装）

只在处理 BioFlow 工作台（仓库 `~/code/bioflow` / `~/.gemini/antigravity/scratch/bioflow` 或 `bioflow_projects` 里的项目）时适用。
怎么做分析、什么时候问用户、记忆和决策怎么记，全部以仓库里的 `AGENTS.md` 和 `LESSONS.md` 为准（在 `bioflow_projects/<项目>` 目录下开对话时先读这两份）；
这里只说插件多出来的东西。两边说法不一样时，听仓库的。

- 用中文回答，先给结论，再给依据（工具输出里的数字和路径）。
- **BioFlow 工具**（MCP 服务 `cli`）：`status`（给 `edits` 看用户改动）、`decide`、`review`、`cards`（给 `card`
  看一张卡全文）只读或只写检查记录，直接用；`propose_lesson`、`add_todo` 会写文件，每次先弹确认。
  能用工具时就别自己拼 shell 命令：工具在沙箱外运行，读得到 Google Drive 上的项目。命令行也只有九个动词
  （`python -m bioflow` 列出：status、plan、run、decide、review、report、origin、learn、colab）。
- **三个钩子**会自动做事，配合它们：
  - 对话开头的【BioFlow 开工快照】就是 `status` 的结果，不必再跑；先处理里面的未读改动（`status` 加 `edits`）和待选决策。
  - 【BioFlow 硬规则】拦下要确认的操作（改 style.json、方法卡、LESSONS.md、git push、colab stop 等），
    向用户说明为什么要做，等用户点头。
  - 每次回答完插件自动审稿（`bioflow review`，含对账）。收到【BioFlow 审稿】时逐条处理：能修就修，
    回答里说错的（数字、方向、说跑了其实没跑、文件或引用不存在）向用户更正，修不了就如实说。
- **做完**只认一个标准：`review` 没有 block（一步做完用 `step` 只查这一步）。交结果前先用它审自己要说的话
  （claims 填回答原文）。出错重试、换备选、记经验由你自己判断：换方法用 `plan method`，经验用 `propose_lesson`。
- **Colab 长任务**：`python -m bioflow colab run` 加 `--detach` 后台开跑，告诉用户「在跑了，跑完我会被叫醒」，然后结束这一轮，
  不要轮询或 sleep。跑完（成功、失败或出错）插件的后台助手会把【BioFlow Colab】消息投回开跑它的对话，
  收到后按消息里的步骤做：读日志、`decide`、`review`，再告诉用户。
- 用户想看课题全貌时，调用 `notebook` 工具打开对话旁的「BioFlow 驾驶舱」侧栏。
