---
description: Show BioFlow decisions waiting for the user, or record the user's answer
argument-hint: "<project> [--resolve KEY OPTION]"
---

BioFlow decisions: $ARGUMENTS

Without `--resolve`: use the `bioflow` MCP tool `decide` (or `.venv/bin/python -m bioflow decide <project>`), and for each
pending `ask` give the question, its options and the recommended one, in Chinese.

With `--resolve KEY OPTION`: record it only if the user gave that choice in their own words in this conversation;
then run `python -m bioflow decide $ARGUMENTS` in the BioFlow repository and say what will rerun.
