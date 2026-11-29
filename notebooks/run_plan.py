# %% [markdown]
# # Run an approved plan.yaml (any project) — the one-command Colab entry
#
#     BIOFLOW_PROJECT=<project>  or  <project>/<sub-topic>   colab exec -f notebooks/run_plan.py
#
# Installs BioFlow if needed, runs every dataset block of plan.yaml (`bioflow run`),
# drafts report/report.md, and exports report.docx when pandoc is present.
# Env: BIOFLOW_PROJECTS (default /content/bioflow_projects), BIOFLOW_DATA, BIOFLOW_QUICK=1.

# %%
import os
import subprocess
import sys
import time
from pathlib import Path

if "google.colab" in sys.modules and not os.environ.get("BIOFLOW_SKIP_INSTALL"):
    repo = next(p for p in ("/content/bioflow", "/content/drive/MyDrive/bioflow") if Path(p).exists())
    subprocess.run("pip freeze | grep -iE '^(pandas|numpy)==' > /tmp/colab_pins.txt; "
                   f"pip -q install -e '{repo}[sc,spatial,extras]' -c /tmp/colab_pins.txt", shell=True, check=True)
    sys.path.insert(0, repo)

from bioflow import draft, plan, recipes  # noqa: E402
from bioflow.project import resolve_topic  # noqa: E402

base = Path(os.environ.get("BIOFLOW_PROJECTS", "/content/bioflow_projects"))
name = os.environ.get("BIOFLOW_PROJECT")
if not name:
    found = sorted([p.parent.name for p in base.glob("*/plan.yaml")]
                   + [f"{p.parents[2].name}/{p.parent.name}" for p in base.glob("*/topics/*/plan.yaml")])
    raise SystemExit(f"set BIOFLOW_PROJECT; plans under {base}: {found}")
project = resolve_topic(base, name)
p = plan.load(project)
print(plan.summary(p))
t0 = time.time()
res = recipes.run_plan(project, p, os.environ.get("BIOFLOW_DATA"), quick=os.environ.get("BIOFLOW_QUICK") == "1")
out = draft.draft_report(project)
print("report draft:", out, "| open AGENT items:", len(draft.todo_markers(out)))
try:
    print("docx:", draft.export(project, "docx", out))
except Exception as e:  # noqa: BLE001
    print("docx export skipped:", e)
print(f"done in {(time.time() - t0) / 60:.1f} min")
