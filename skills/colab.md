---
name: bioflow-colab
description: Run BioFlow on Google Colab from the Mac with the `colab` CLI (google-colab-cli) — create a CPU/GPU runtime, push the BioFlow code from the local git clone, run scripts or notebooks (including the verification notebook notebooks/01_verify_sc_spatial.ipynb), and move data and results between the VM and MyDrive/bioflow_projects (directly over rclone when the `gdrive` remote exists). Use whenever a BioFlow step, a 生信分析 or a notebook should run on Colab, or the user says "在 Colab 上跑", "用 Colab 验证", "上 GPU". Replaces the old colab-mcp (removed 2026-11-28); never use colab-mcp or a browser Colab tab.
---

# BioFlow on Colab via the `colab` CLI

Generic CLI reference: run `colab skill` (bundled SKILL.md) or `colab help <cmd>`. This file only adds what is specific to BioFlow on this Mac.

## Runtime choice & lifecycle (user rules, updated 2026-12-03)

1. Route tasks in two tiers (`AGENTS.md`): run **Tier 1** pure-CPU lightweight downstream tasks on existing tables/`plot_data` (GSEA/ORA with offline `_library/_msigdb_cache`, figure redraws, gene summaries; < 2 min, < 6 GB RAM) directly in local Python/`.venv`. For **Tier 2** heavy compute (full PyDESeq2, scRNA/spatial pipelines, large downloads, or when requested), run on a Colab **v5e1 TPU** — check `colab sessions` first and reuse an active named session (`bf`) whenever one is already running.
2. When no session is active, ask for a **v5e1 TPU** first (`colab new -s $S --tpu v5e1` or `colab_monitor new $S --gpu-wait 0`). Do not waste 3 minutes waiting on G4 GPU first.
3. If `v5e1` is unavailable, **ask the user** before switching to T4/L4/G4 GPU or CPU. Never fall back silently.
4. **Never auto-stop or delete a named Colab runtime** after a run or failure (do **not** pass `--stop` and do **not** run `colab stop` automatically). Keep the VM online until the user explicitly decides to stop/delete it (do not run fake/dummy idle-timeout bypass loops). Only clean up unnamed orphan runtimes left by an aborted `colab new` (`colab_monitor orphans --release`).

## Data route in one paragraph

With an rclone remote `gdrive`, `colab_monitor run --project P [--pull data/…]` copies inputs Drive → VM and
results VM → Drive inside Google's network (`rclone copy`, never `sync`; notebook files come back by `note sync`).
`rclone` runs on the VM, so a proxy error on the Mac is never a reason for `--transfer upload`. Check the route
without a VM: `$PY -m bioflow.colab_monitor drive` (exit 0 = ready). Setup, credentials, lost connections and the
Drive mount: `skills/colab_reference.md`.

## Standard run (agent can do all of it, no user click)

```bash
DRIVE=$(ls -d ~/Library/CloudStorage/GoogleDrive-*/我的云端硬盘 | head -1)
REPO=~/code/bioflow       # the git clone (needed from step 1 on)
PY=$REPO/.venv/bin/python # Mac env with BioFlow installed (uv venv; system python3 is 3.9)
S=bf                      # always name the session
W=$(mktemp -d)            # local scratch, never write into the repo

# 1. runtime: v5e1 TPU first (user rule 2026-12-03); ask the user before switching to T4/L4/G4 or CPU.
#    `colab_monitor new` cleans up a timed-out request (`colab stop` + orphan release: a `colab new`
#    killed mid-assignment leaves a billed runtime with no session name), and writes every attempt to
#    the connection ledger (_runs/allocations.jsonl) that the notebook's Colab panel shows.
#    Exit code 3 = ask the user.
(cd "$REPO" && $PY -m bioflow.colab_monitor new $S --gpu-wait 0) \
  || echo "No v5e1 available: ask the user before switching to T4/L4 or CPU"

# 2. push code: the committed HEAD of the local clone (no GitHub token ever goes to the VM;
#    commit first, uncommitted edits are not in the archive). Unpack to bioflow_src/ so /content/bioflow
#    does not shadow the bioflow Python package.
git -C $REPO pull --rebase --autostash
git -C $REPO archive --format=tar.gz --prefix=bioflow_src/ -o $W/bioflow.tgz HEAD
colab upload -s $S $W/bioflow.tgz /content/bioflow.tgz
printf '%s\n' '%%bash' 'cd /content && rm -rf bioflow bioflow_src && tar -xzf bioflow.tgz && pip install -q --no-deps -e /content/bioflow_src' | colab exec -s $S

# 3. an approved plan.yaml (the usual case): ONE command sets the run parameters in the VM
#    (BIOFLOW_PROJECTS=/content/bioflow_projects, BIOFLOW_PROJECT, BIOFLOW_QUICK, BIOFLOW_DATA,
#    BIOFLOW_SKIP_INSTALL, any --env KEY=VALUE), registers the run for the panel, brings the notebook
#    files and every --pull input directly from Drive via rclone, runs every dataset, the figures,
#    the report draft and report.docx, pushes results directly to Drive via rclone, and `note sync`s
#    the notebook files. Do NOT pass --stop: keep the VM alive until the user decides to delete it.
P=<project>; PROG=${P%%/*}
(cd "$REPO" && $PY -m bioflow.colab_monitor run $S notebooks/run_plan.py --project $P --quick \
   --transfer rclone --pull data/processed/<dataset> --log $W/run.log)
#    The panel's "运行参数" box builds this command; add --pull (and omit --stop).
#    Long runs (more than a few minutes) in Antigravity: add --detach. The command returns at once, the run
#    goes on in its own process (output: _runs/$S.out), and when it ends (done, failed or crashed) one line
#    goes into <projects>/_runs/events.jsonl. The BioFlow plugin watches that file and wakes the conversation
#    that started the run with the exit code and the log tail. So: start with --detach, tell the user it is
#    running and that you will be woken, end your turn. Do not poll, sleep or keep the chat busy.
# 3b. other scripts or the verification notebook: same command with that script
#     (`run $S my_step.py --project $P ...`); without --project nothing is moved:
cp "$REPO/notebooks/01_verify_sc_spatial.ipynb" $W/
colab exec -s $S -f $W/01_verify_sc_spatial.ipynb --timeout 900 > $W/run.log 2>&1
#     outputs are saved to $W/01_verify_sc_spatial_output.ipynb

# 3c. the notebook's 环境 pane (RStudio-like object list): `run` takes a snapshot of the kernel after every
#     script by itself (a few KB JSON: names, types, shapes, memory, AnnData obs/var/layers/obsm keys;
#     nothing is downloaded). After your own `colab exec` cells take one by hand:
(cd "$REPO" && $PY -m bioflow.colab_monitor env $S)

# 4. relay what needs the user (AGENTS.md "Decisions"): pending asks and new notices
(cd "$REPO" && $PY -m bioflow decisions "$DRIVE/bioflow_projects/$P")

# 5. ONLY release the VM when the user explicitly asks to stop/delete it:
# colab stop -s $S
# (cd "$REPO" && $PY -m bioflow.colab_monitor end $S)
```

Manual tar route (old way, still what `--transfer upload` does; use by hand only for unusual layouts):
`tar` the files from `$DRIVE/bioflow_projects`, `colab upload` to `/content/`, untar into
`/content/bioflow_projects`; after the run `tar -czf /content/out.tgz` on the VM, `colab download`, untar to
`$W/out` and `$PY -m bioflow note sync $W/out "$DRIVE/bioflow_projects"` (merges datasets.yaml/progress.md,
keeps the local todo.md).

Notes:
- `init_project(topic)` slugifies the topic, so the folder name differs from the topic string; `ls` before tarring a single project.
- If the notebook's first cell finds `/content/bioflow`, it skips `drive.mount` and prints "Drive not mounted ..."; that is expected here because step 3 already set `BIOFLOW_PROJECTS`.
- Pass criteria for `01_verify_sc_spatial`: cell type accuracy 1.0; the 4 planted DE genes found with matching sign (Cxcl2, Hmox1, Mt2 up, Cyp7a1 down); pericentral/periportal map 1:1 to the two leiden clusters; all 3 `*.check.json` show `ok: True`. Last passed via CLI on 2026-11-28.
- Upload/download move one file at a time, so always tar.
- Resource library: `MyDrive/bioflow_projects/_library/` holds the shared user resource library. `--pull` is relative to the big project, so for `library:<id>` on the VM copy it by hand once: `rclone copy gdrive:bioflow_projects/_library/<id> /content/bioflow_projects/_library/<id>` in a `%%bash` cell after uploading the conf, or tar `_library/<id>/genesets.gmt` and upload it.

## Safety

- **Never auto-stop a named runtime**: do not pass `--stop` or run `colab stop -s <name>` automatically after runs or errors; keep the session alive until the user explicitly tells you to delete/stop it. Always check `colab sessions` and report active sessions to the user.
- Only release unnamed orphan runtimes left by failed/aborted `colab new` calls (`colab_monitor orphans --release`).
- Never run `colab repl`, bare `colab ssh`, or `colab auth` from an agent.
