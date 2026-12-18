---
description: Draft, check, conclude or export the BioFlow report for a project
argument-hint: "draft|check|conclude|export <project>"
---

BioFlow report: $ARGUMENTS

1. Load `bioflow-core` and `report-writer` (and `figures` if figures change; `paper-writer` for a manuscript).
2. Run `.venv/bin/python -m bioflow report $ARGUMENTS` in the BioFlow repository (`report -h` lists draft, check,
   conclude, export, new).
3. Then `python -m bioflow review <project> --step report`. Never invent a citation, DOI or accession; mark unverified ones `UNVERIFIED`.
