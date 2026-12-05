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

## Facts about this setup

- CLI: `/Users/cc/.local/bin/colab` (uv tool `google-colab-cli`, 0.8.0). Auth is oauth2 and already signed in; check with `colab whoami` and `colab usage` (compute-unit balance).
- Google Drive for Desktop mirrors MyDrive at
  `~/Library/CloudStorage/GoogleDrive-<account>/我的云端硬盘/` (the folder name is Chinese; find it with `ls ~/Library/CloudStorage`). Call it `$DRIVE` below.
  - Code: the git clone `$REPO=~/code/bioflow` of the private GitHub repo `foldenpaper/bioflow`
    (never inside the Drive folder: Drive sync corrupts `.git`). `MyDrive/bioflow` is retired.
  - Outputs: `$DRIVE/bioflow_projects` (= `MyDrive/bioflow_projects`)
- Every `colab` command run from a shell tool: add `</dev/null` where it might wait for input, and pass `--timeout 900` (or `0`) to `exec` for steps that print nothing for >30 s (pip install, DE).
- Kernel state persists between `colab exec` calls in the same session.

## Data route: rclone straight between the VM and Drive (preferred)

When the Mac's rclone.conf has a Google Drive remote named `gdrive`, `colab_monitor run --project P`
moves the data inside Google's network (`bioflow/drive_sync.py`), nothing big goes through the Mac:

- **in**: the small notebook files (project.json, plan.yaml, datasets.yaml, progress.md, decisions.yaml of
  the big project and the topic) go Mac → VM by tar, fresh from the local mirror; every `--pull PATH`
  (relative to the big project, e.g. `data/processed/GSE1`, `data/raw`) is `rclone copy`'d Drive → VM local
  disk `/content/bioflow_projects/<project>/PATH`. Copy to local SSD, never a FUSE mount: h5ad/HDF5 and many
  small files break on a mounted Drive.
- **out** (also after a failed script): `rclone copy --update` of the whole big project VM → Drive.
  Never `rclone sync` (it deletes what the VM does not have). `--update` never overwrites a file that is
  newer on Drive. Excluded at the big-project and topic level: todo.md, progress.md, datasets.yaml,
  decisions.yaml, plan.yaml, plan.md, project.json, edits.jsonl (the user may edit them in the notebook
  page during the run). The run's progress.md, datasets.yaml, decisions.yaml come back by tar and are
  merged by `note sync` (todo.md stays local).
- **credentials**: only the `[gdrive]` section of rclone.conf goes to the VM, as `/tmp/.bioflow_rclone.conf`
  (chmod 600), uploaded before each copy and deleted right after it (script `finally` + a second delete from
  the Mac), so it is not on the VM while the analysis runs.
- **always prefer `rclone` on the VM**: `rclone` executes **inside the Colab VM** on Google's datacenter network
  (seconds per copy) and never traverses the Mac's proxy or broadband. Never switch to `--transfer upload` just
  because a local `rclone` command on the Mac hits a proxy TLS error.
- **no `gdrive` remote**: `--transfer auto` (default) falls back to the tar route through the Mac only when no
  `gdrive` remote exists in `rclone.conf`. `--transfer rclone` refuses instead of falling back; `--transfer none`
  moves nothing (old behaviour).

- **lost connection**: the colab client sometimes prints `RuntimeError: Connection was lost.` and then hangs instead of exiting. Each copy runs under a watchdog: 20 s after such an error (or after `BIOFLOW_RCLONE_TIMEOUT`, default 6 h) the client is killed and the copy runs once more (rclone copy is idempotent); a second failure stops the run and still pushes what exists, while keeping the VM online for inspection unless `--stop` was explicitly requested.

Check it without starting a VM: `$PY -m bioflow.colab_monitor drive` (exit 0 = direct route ready).

### One-time setup on the Mac (the user does it once)

```bash
brew install rclone            # or: curl https://rclone.org/install.sh | sudo bash
rclone config                  # n → name: gdrive → storage: drive → client_id/secret: Enter (rclone's own)
                               # → scope: 1 (full drive) → browser login → shared drive: n
rclone lsd gdrive:             # must list MyDrive, including bioflow_projects
```

- rclone's built-in client_id works and its refresh token does not expire, but its quota is shared by all
  rclone users; thousands of small files can hit `userRateLimitExceeded` (rclone retries). For a private
  client_id from Google Cloud Console, **publish the OAuth consent screen "In production"**: in "Testing"
  Google expires refresh tokens after 7 days.
- The `drive` scope can read, change and delete the whole Drive; that is why only that section goes to the
  VM and only for the copy.
- The same remote serves `bioflow baidu` (`skills/baidu.md`).
- Projects live at `gdrive:bioflow_projects` (= MyDrive/bioflow_projects); another location:
  `BIOFLOW_DRIVE_ROOT=<path in MyDrive>`.
- After the push, Drive for Desktop needs seconds to a minute to show the new results on the Mac; a page
  refresh or `bioflow decisions` right away may still show the old state. The notebook files are already
  local (note sync), only results lag.
- `rclone mount` on the VM: not used (FUSE stalls). Raw data larger than the VM disk (~70–200 GB): pull and
  process it per sample or batch, delete, then the next.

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

## Optional: mount Drive on the VM (needs the user; not yet tested end to end)

Superseded by the rclone route above; use only when no `gdrive` remote can be set up.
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
Then set `BIOFLOW_PROJECTS=/content/drive/MyDrive/bioflow_projects` and run with `--transfer none` (nothing to move). The mount lasts only for that VM.

## Safety

- **Never auto-stop a named runtime**: do not pass `--stop` or run `colab stop -s <name>` automatically after runs or errors; keep the session alive until the user explicitly tells you to delete/stop it. Always check `colab sessions` and report active sessions to the user.
- Only release unnamed orphan runtimes left by failed/aborted `colab new` calls (`colab_monitor orphans --release`).
- Never run `colab repl`, bare `colab ssh`, or `colab auth` from an agent.
