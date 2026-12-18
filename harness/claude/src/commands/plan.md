---
description: Start or check a BioFlow analysis plan (topic intake, datasets, plan.yaml)
argument-hint: "<project> [--gse GSE…] [--check] | intake <topic>"
---

Plan work in BioFlow: $ARGUMENTS

1. Load the `bioflow-core` skill, then `topic-intake` for a new topic or `bioflow-workflow` (step 1–2) for an existing project,
   and the omics skill of each dataset in the plan.
2. Run the matching form in the BioFlow repository: `.venv/bin/python -m bioflow plan $ARGUMENTS`
   (`plan <project> --gse …` writes plan.yaml, `plan <project> --check` checks it; `plan -h` for the rest).
3. Then `python -m bioflow review <project> --step plan`. **Stop and ask the user to approve the plan** before any run;
   this is the one approval the workflow needs.
