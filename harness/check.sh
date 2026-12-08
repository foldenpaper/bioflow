#!/usr/bin/env bash
# check.sh —— 只看不改：检查 agy 有没有正确加载 BioFlow 插件，以及当前默认模型。
echo "== agy 版本";        agy --version 2>&1 | head -3
echo; echo "== 插件";      agy plugin list 2>&1 | head -20
echo; echo "== MCP 服务";  agy mcp list 2>&1 | head -20
echo; echo "== 技能文件（插件里）"; ls ~/.gemini/config/plugins/bioflow/skills 2>/dev/null || echo "  没找到，先跑 python -m bioflow install-agent"
echo; echo "== 你的账号能用的模型"; agy models 2>&1 | head -30
echo; echo "== 保存的默认模型（settings.json 里的 model）"
python3 -c "import json,os;p=os.path.expanduser('~/.gemini/antigravity-cli/settings.json');print('  ', json.load(open(p)).get('model') or '（没设，用账号默认）')" 2>/dev/null || echo "   读不到 settings.json"
echo; echo "== 最近 5 次工具调用记录"; tail -5 ~/.gemini/bioflow/tool_log.jsonl 2>/dev/null || echo "  还没有记录"
