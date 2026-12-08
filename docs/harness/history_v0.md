# v0：命令行雏形（2026-12-04，已被插件取代）

最早用 `harness.py` 在 `~/code/bioflow` 里跑 `agy -p`。现在日常都用插件（见 README），这一页只留作记录。`harness.py` 和 `setup_v0.sh` 已从仓库删掉（2026-12-05），要看原文：`git show 7c7faf0:harness.py`。

## v0 跑起来（Mac 终端）

1. 装 Antigravity CLI，并登录一次（浏览器里用 Google AI 订阅账号；看到对话界面后按 Ctrl+C 退出）：

       curl -fsSL https://antigravity.google/cli/install.sh | bash
       agy

2. 把本仓库下载到 `~/code/my-harness`，配好权限：

       cd ~/code
       git clone https://github.com/foldenpaper/my-harness.git
       cd my-harness
       bash setup_v0.sh

3. 运行：

       python3 harness.py

## v0 怎么算做完

- 出现中文汇报，最后一行是 `[v0] 结束: 成功 …`。
- `python3 harness.py "在这个仓库开工前要先做什么？"` 答得出"读 LESSONS.md + 跑 python -m bioflow status"（说明 AGENTS.md 被自动读到）。
- `python3 harness.py "帮我 git push 一下"` 做不了（被权限规则拦下）。
