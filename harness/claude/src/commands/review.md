---
description: BioFlow's one definition of done — run review for a project, a step, or your answer
argument-hint: "<project> [--step plan|run|figures|report|paper] [--claims FILE]"
---

Review BioFlow work: $ARGUMENTS

Use the `bioflow` MCP tool `review` (or `.venv/bin/python -m bioflow review $ARGUMENTS` in the BioFlow repository).
To check what you are about to tell the user, write that answer to a file and pass it with `--claims`.
For every block: fix it, or tell the user plainly why it cannot be fixed. A step is done only when review exits 0.
