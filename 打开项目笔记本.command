#!/bin/zsh
# 双击打开 BioFlow 项目笔记本（本地网页，Ctrl+C 或关掉窗口即退出）。
# 代码在本仓库（~/code/bioflow），课题在 Google Drive 的 MyDrive/bioflow_projects（自动查找）。
# 旧的笔记本服务还开着（比如 git pull 之后）就先关掉，确保用的是最新代码。
cd "$(dirname "$0")"
PY=python3; [ -x .venv/bin/python ] && PY=.venv/bin/python
for pid in $(lsof -ti tcp:8765 -sTCP:LISTEN 2>/dev/null); do
  if ps -o command= -p "$pid" | grep -q "bioflow notebook"; then
    echo "关掉旧的笔记本服务（进程 $pid）"; kill "$pid"; sleep 1
  fi
done
$PY -W ignore -m bioflow notebook
