---
name: bioflow-colab-reference
description: Reference for BioFlow on Colab — setup facts on the Mac, the rclone data route in detail (what moves, credentials, lost connections), one-time rclone setup and the optional Drive mount. Read when skills/colab.md is not enough or a transfer fails.
---

# BioFlow on Colab: reference

The everyday steps are in `skills/colab.md`; this is the detail behind them.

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


## Official packages the method cards call (install once per VM)

Since v0.53.0 the rewritten cards call the authors' own packages (`implementation.kind: wrapper` in card.yaml);
a card whose R package is missing is skipped by `bioflow bench` with "missing R packages", never silently
replaced. Colab's Ubuntu image ships R; the Debian/Ubuntu `r-bioc-*` / `r-cran-*` binaries are the fastest route.

```bash
apt-get install -y -q r-base-core r-cran-matrix r-cran-jsonlite r-cran-remotes liblapack-dev libblas-dev gfortran \
  r-bioc-limma r-bioc-gsva r-bioc-aucell r-bioc-slingshot r-bioc-consensusclusterplus r-bioc-preprocesscore \
  r-bioc-biocneighbors r-cran-seurat \
  r-bioc-edger r-bioc-deseq2 r-cran-survival r-cran-factominer r-cran-matrixstats r-bioc-fgsea r-bioc-clusterprofiler \
  r-bioc-pcamethods r-cran-imputelcmd
Rscript -e 'BiocManager::install(c("UCell","tradeSeq","KSEAapp","TOAST","SingleCellExperiment"), update=FALSE, ask=FALSE)'
# GitHub-only packages: clone and install_local (the GitHub API may be rate limited on the VM)
for r in xzhoulab/SPARK PaulingLiu/ROGUE sunduanchen/Scissor Danko-Lab/BayesPrism Lothelab/CMScaller jyyulab/NetBID xuranw/MuSiC; do
  git clone -q --depth 1 https://github.com/$r.git /tmp/gh_$(basename $r)
done
Rscript -e 'for (d in c("/tmp/gh_SPARK","/tmp/gh_ROGUE","/tmp/gh_Scissor","/tmp/gh_BayesPrism/BayesPrism","/tmp/gh_CMScaller","/tmp/gh_NetBID","/tmp/gh_MuSiC")) remotes::install_local(d, upgrade="never")'
pip install commot pybanksy cytotrace2-py infercnvpy   # Python packages used by spatial_ccc_commot, banksy_spatial_domains, cytotrace2_potency, cnv_malignancy_inference
```

Scissor 2.0.0 fails to compile on R >= 4.6 (-Werror=format-security in its old RcppExports.cpp): run
`Rscript -e 'Rcpp::compileAttributes("/tmp/gh_Scissor")'` before install_local. Checked on Colab 2026-12-07 (R 4.6.2,
most packages from Colab's r2u binaries).

NetBID2 depends on about 30 Bioconductor/CRAN packages (DESeq2, GEOquery, biomaRt, ComplexHeatmap, MCMCglmm,
msigdbr, …); install those first with apt or BiocManager. Check what a card still lacks with
`python -c "from bioflow import rcall, methods; print(rcall.missing(methods.get('<card>')['requires']['r_packages']))"`.
