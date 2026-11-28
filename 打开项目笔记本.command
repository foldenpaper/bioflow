#!/bin/zsh
# 双击打开 BioFlow 项目笔记本（本地网页，Ctrl+C 或关掉窗口即退出）
cd "$(dirname "$0")"
export BIOFLOW_PROJECTS="${BIOFLOW_PROJECTS:-$(cd .. && pwd)/bioflow_projects}"
python3 -W ignore -m bioflow notebook
