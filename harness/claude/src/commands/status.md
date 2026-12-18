---
description: BioFlow snapshot — projects, unread notebook edits, pending decisions, open todos
argument-hint: "[project]"
---

Show the BioFlow status for: $ARGUMENTS (empty = every project).

Use the `bioflow` MCP tool `status` (pass the project if one was given). If the MCP server is not available, run
`.venv/bin/python -m bioflow status $ARGUMENTS` in the BioFlow repository (see the `bioflow-core` skill for where it is).
If a project has unread notebook edits, look at them (`status edits <project>`) and act on them first; relay pending
`ask` decisions with their options and the recommended one. Answer in Chinese: what needs the user first, then the rest.
