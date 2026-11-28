#!/bin/zsh
# 双击打开 BioFlow 项目笔记本（本地网页，Ctrl+C 或关掉窗口即退出）。
# 代码在本仓库（~/code/bioflow），课题在 Google Drive 的 MyDrive/bioflow_projects（自动查找）。
cd "$(dirname "$0")"
PY=python3; [ -x .venv/bin/python ] && PY=.venv/bin/python
$PY -W ignore -m bioflow notebook
