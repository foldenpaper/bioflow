---
description: Run an approved BioFlow plan (local light work or Colab), then relay decisions
argument-hint: "<project> [--only ID…] [--report] [--dry-run]"
---

Run the approved BioFlow plan: $ARGUMENTS

1. Load `bioflow-core`, `bioflow-workflow` (compute routing) and the omics skills of the datasets.
   Light CPU work on existing tables (< 2 min, < 6 GB) runs locally; anything heavier goes to Colab with `bioflow-colab`
   (`colab run … --detach`, never auto-stop a named runtime).
2. Preview first when unsure: `.venv/bin/python -m bioflow run $ARGUMENTS --dry-run`, then run it.
3. Afterwards relay every "[needs your choice]" item with its options and the recommended one (`decide <project>`),
   and run `python -m bioflow review <project> --step run`. Fix each block or say why not.
