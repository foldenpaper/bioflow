---
name: bioflow-colab
description: Run BioFlow on Google Colab from the Mac with the `colab` CLI (google-colab-cli) — create a CPU/GPU runtime, push the BioFlow code from the local Google Drive mirror, run scripts or notebooks (including the verification notebook notebooks/01_verify_sc_spatial.ipynb), and bring results back to MyDrive/bioflow_projects. Use whenever a BioFlow step, a 生信分析 or a notebook should run on Colab, or the user says "在 Colab 上跑", "用 Colab 验证", "上 GPU". Replaces the old colab-mcp (removed 2026-11-28); never use colab-mcp or a browser Colab tab.
---

# BioFlow on Colab via the `colab` CLI

Generic CLI reference: run `colab skill` (bundled SKILL.md) or `colab help <cmd>`. This file only adds what is specific to BioFlow on this Mac.

## Runtime choice (user rule, 2026-11-28)

1. Ask for a **G4 GPU** first and wait at most 3 minutes for it.
2. If none is assigned in time, `colab stop -s $S`, then ask for a **v5e1 TPU**.
3. If neither is available, **ask the user** before falling back to CPU. Do not use CPU silently.

## Facts about this setup

- CLI: `/Users/cc/.local/bin/colab` (uv tool `google-colab-cli`, 0.8.0). Auth is oauth2 and already signed in; check with `colab whoami` and `colab usage` (compute-unit balance).
- Google Drive for Desktop mirrors MyDrive at
  `~/Library/CloudStorage/GoogleDrive-<account>/我的云端硬盘/` (the folder name is Chinese; find it with `ls ~/Library/CloudStorage`). Call it `$DRIVE` below.
  - Code: the git clone `$REPO=~/code/bioflow` of the private GitHub repo `foldenpaper/bioflow`
    (never inside the Drive folder: Drive sync corrupts `.git`). `MyDrive/bioflow` is retired.
  - Outputs: `$DRIVE/bioflow_projects` (= `MyDrive/bioflow_projects`)
- Every `colab` command run from a shell tool: add `</dev/null` where it might wait for input, and pass `--timeout 900` (or `0`) to `exec` for steps that print nothing for >30 s (pip install, DE).
- Kernel state persists between `colab exec` calls in the same session.

## Standard run (agent can do all of it, no user click)

The VM does not see Drive unless it is mounted, and mounting needs the user's click (see below). So by default move files through the local Drive mirror:

```bash
DRIVE=$(ls -d ~/Library/CloudStorage/GoogleDrive-*/我的云端硬盘 | head -1)
REPO=~/code/bioflow       # the git clone (needed from step 1 on)
PY=$REPO/.venv/bin/python # Mac env with BioFlow installed (uv venv; system python3 is 3.9)
S=bf                      # always name the session
W=$(mktemp -d)            # local scratch, never write into the repo

# 1. runtime: G4 GPU (3-minute limit) -> v5e1 TPU -> ask the user before CPU.
#    `colab_monitor new` does the fallback, cleans up a timed-out request (`colab stop` + orphan
#    release: a `colab new` killed mid-assignment leaves a billed runtime with no session name),
#    and writes every attempt to the connection ledger (_runs/allocations.jsonl) that the
#    notebook's Colab panel shows (success rate, wait times, by hour). Exit code 3 = ask the user.
(cd "$REPO" && $PY -m bioflow.colab_monitor new $S) \
  || echo "No G4 or v5e1: ask the user before using CPU"

# 2. push code: the committed HEAD of the local clone (no GitHub token ever goes to the VM;
#    commit first, uncommitted edits are not in the archive)
git -C $REPO pull --rebase --autostash
git -C $REPO archive --format=tar.gz --prefix=bioflow/ -o $W/bioflow.tgz HEAD
colab upload -s $S $W/bioflow.tgz /content/bioflow.tgz
printf '%s\n' '%%bash' 'cd /content && rm -rf bioflow && tar -xzf bioflow.tgz && ls bioflow' | colab exec -s $S

# 3. projects go to local VM disk, copied back in step 5
echo 'import os; os.environ["BIOFLOW_PROJECTS"]="/content/bioflow_projects"' | colab exec -s $S
# 3b. for an existing project, carry its notebook so methods.run(..., dataset=...) on the VM
#     appends to the same ledger and progress. P = project folder name, or <project>/topics/<slug>
#     for a sub-topic: then the big project's ledger and shared decisions go along (PROG). To reuse
#     the big project's processed objects instead of recomputing, also add $PROG/data/processed/<dataset>
#     (`bioflow topic list $PROG` shows them with size and settings signature).
P=<project>; PROG=${P%%/*}; (cd "$DRIVE/bioflow_projects" && COPYFILE_DISABLE=1 tar -czf $W/nb.tgz \
  $(ls -d $PROG/project.json $PROG/plan.yaml $PROG/datasets.yaml $PROG/progress.md $PROG/decisions.yaml \
          $P/project.json $P/plan.yaml $P/datasets.yaml $P/progress.md $P/decisions.yaml 2>/dev/null | sort -u))
colab upload -s $S $W/nb.tgz /content/nb.tgz
printf '%s\n' '%%bash' 'mkdir -p /content/bioflow_projects && tar -xzf /content/nb.tgz -C /content/bioflow_projects' | colab exec -s $S

# 4a. verification notebook (installs [sc,spatial] itself, ~3 min on CPU)
cp "$REPO/notebooks/01_verify_sc_spatial.ipynb" $W/
colab exec -s $S -f $W/01_verify_sc_spatial.ipynb --timeout 900 > $W/run.log 2>&1
#     outputs are saved to $W/01_verify_sc_spatial_output.ipynb
# 4b. or any script:  colab exec -s $S -f my_step.py --timeout 900
# 4c. an approved plan.yaml (the usual case): one command runs every dataset, the figures,
#     the report draft and report.docx. `colab_monitor run` sets the run parameters in the VM
#     (BIOFLOW_PROJECT, BIOFLOW_QUICK, BIOFLOW_DATA, BIOFLOW_SKIP_INSTALL, any --env KEY=VALUE),
#     registers the run with them so the panel shows project, parameters and log tail, then
#     executes the script. The panel's "运行参数" box builds this command. --quick is the default
#     for framework checks (light runs; full data only when the user asks).
(cd "$REPO" && $PY -m bioflow.colab_monitor run $S notebooks/run_plan.py --project $P --quick --log $W/run.log)

# 5. pull results back into MyDrive/bioflow_projects (Drive for Desktop syncs it up).
#    `note sync` copies results and MERGES datasets.yaml / progress.md (newer step wins) and
#    keeps the local todo.md, so the open notebook page refreshes without losing local edits.
printf '%s\n' '%%bash' 'cd /content/bioflow_projects && ls && tar -czf /content/out.tgz .' | colab exec -s $S
colab download -s $S /content/out.tgz $W/out.tgz
mkdir -p $W/out && tar -xzf $W/out.tgz -C $W/out
(cd "$REPO" && $PY -m bioflow note sync $W/out "$DRIVE/bioflow_projects")
# 5b. relay what needs the user (AGENTS.md "Decisions"): pending asks and new notices
(cd "$REPO" && $PY -m bioflow decisions "$DRIVE/bioflow_projects/$P")

# 6. always release the VM, then mark the run finished for the panel
colab stop -s $S
(cd "$REPO" && $PY -m bioflow.colab_monitor end $S)
```

Notes:
- `init_project(topic)` slugifies the topic, so the folder name differs from the topic string; `ls` before tarring a single project.
- If the notebook's first cell finds `/content/bioflow`, it skips `drive.mount` and prints "Drive not mounted ..."; that is expected here because step 3 already set `BIOFLOW_PROJECTS`.
- Pass criteria for `01_verify_sc_spatial`: cell type accuracy 1.0; the 4 planted DE genes found with matching sign (Cxcl2, Hmox1, Mt2 up, Cyp7a1 down); pericentral/periportal map 1:1 to the two leiden clusters; all 3 `*.check.json` show `ok: True`. Last passed via CLI on 2026-11-28.
- Upload/download move one file at a time, so always tar.
- Resource library: `MyDrive/bioflow_projects/_library/` holds the shared user resource library (accessible directly when Drive is mounted, or by bundling `_library/<id>/genesets.gmt` alongside `nb.tgz` when running without Drive mount so `library:<id>` works on the VM).

## Optional: mount Drive on the VM (needs the user; not yet tested end to end)

Use only for large inputs already on Drive (FASTQ, big h5ad) that should not travel through the Mac.
`colab drivemount -s $S` opens a Google consent page in the user's browser and then waits for Enter. With `</dev/null` it sends Enter at once and fails with 400. Do this instead:

```bash
: > $W/dm.in             # empty file; works across separate shell calls
(tail -f $W/dm.in | colab drivemount -s $S > $W/dm.log 2>&1 &)   # run in background
# tell the user: "Approve the Google Drive page that just opened in your browser, then tell me"
# after they confirm:
echo >> $W/dm.in          # this is the Enter keypress
sleep 20; cat $W/dm.log   # should report success; then /content/drive/MyDrive/... exists
pkill -f "tail -f $W/dm.in"
```
Then set `BIOFLOW_PROJECTS=/content/drive/MyDrive/bioflow_projects` and skip steps 2 and 5. The mount lasts only for that VM.

## Safety

- `colab stop -s <name>` at the end of every run, also after failures; `colab sessions` must show nothing left.
- `colab run script.py` (new + exec + stop) suits a self-contained script that needs no uploaded code.
- Never run `colab repl`, bare `colab ssh`, or `colab auth` from an agent.
