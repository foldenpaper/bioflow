---
name: bioflow-colab
description: Run BioFlow on Google Colab from the Mac with the `colab` CLI (google-colab-cli) — create a CPU/GPU runtime, push the BioFlow code from the local git clone, run scripts or notebooks (including the verification notebook notebooks/01_verify_sc_spatial.ipynb), and move data and results between the VM and MyDrive/bioflow_projects (directly over rclone when the `gdrive` remote exists). Use whenever a BioFlow step, a 生信分析 or a notebook should run on Colab, or the user says "在 Colab 上跑", "用 Colab 验证", "上 GPU". Replaces the old colab-mcp (removed 2026-11-28); never use colab-mcp or a browser Colab tab.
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
  the Mac), so it is not on the VM while the analysis runs; never under `/content/bioflow_projects` or git.
  `--stop` ends the VM.
- **no `gdrive` remote**: `--transfer auto` (default) falls back to the tar route through the Mac:
  `--pull` paths are uploaded from the local Drive mirror, the whole project comes back and is `note sync`'d.
  `--transfer rclone` refuses instead of falling back; `--transfer none` moves nothing (old behaviour).

- **lost connection**: the colab client sometimes prints `RuntimeError: Connection was lost.` and then hangs instead of exiting. Each copy runs under a watchdog: 20 s after such an error (or after `BIOFLOW_RCLONE_TIMEOUT`, default 6 h) the client is killed and the copy runs once more (rclone copy is idempotent); a second failure stops the run, still pushes what exists, and `--stop` still ends the VM.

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

# 3. an approved plan.yaml (the usual case): ONE command sets the run parameters in the VM
#    (BIOFLOW_PROJECTS=/content/bioflow_projects, BIOFLOW_PROJECT, BIOFLOW_QUICK, BIOFLOW_DATA,
#    BIOFLOW_SKIP_INSTALL, any --env KEY=VALUE), registers the run for the panel, brings the notebook
#    files and every --pull input to the VM, runs every dataset, the figures, the report draft and
#    report.docx, pushes the results to Drive, `note sync`s the notebook files, and with --stop ends the VM
#    (all of it also after a failure). P = project folder name, or <project>/topics/<slug> for a sub-topic.
#    --pull: inputs the run needs that are already on Drive, e.g. the big project's processed objects
#    (`bioflow topic list $PROG` shows them with size and settings signature) or downloaded raw data
#    (then --data /content/bioflow_projects/$PROG/data/raw). --quick is the default for framework checks.
P=<project>; PROG=${P%%/*}
(cd "$REPO" && $PY -m bioflow.colab_monitor run $S notebooks/run_plan.py --project $P --quick \
   --pull data/processed/<dataset> --log $W/run.log --stop)
#    The panel's "运行参数" box builds this command; add --pull and --stop to it.
# 3b. other scripts or the verification notebook: same command with that script
#     (`run $S my_step.py --project $P ...`); without --project nothing is moved:
cp "$REPO/notebooks/01_verify_sc_spatial.ipynb" $W/
colab exec -s $S -f $W/01_verify_sc_spatial.ipynb --timeout 900 > $W/run.log 2>&1
#     outputs are saved to $W/01_verify_sc_spatial_output.ipynb

# 4. relay what needs the user (AGENTS.md "Decisions"): pending asks and new notices
(cd "$REPO" && $PY -m bioflow decisions "$DRIVE/bioflow_projects/$P")

# 5. always release the VM (already done by --stop; harmless twice), then mark the run finished
colab stop -s $S
(cd "$REPO" && $PY -m bioflow.colab_monitor end $S)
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

- `colab stop -s <name>` at the end of every run, also after failures; `colab sessions` must show nothing left.
- `colab run script.py` (new + exec + stop) suits a self-contained script that needs no uploaded code.
- Never run `colab repl`, bare `colab ssh`, or `colab auth` from an agent.
