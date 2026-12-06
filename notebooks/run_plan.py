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

base = Path(os.environ.get("BIOFLOW_PROJECTS", "/content/bioflow_projects"))
name = os.environ.get("BIOFLOW_PROJECT")

if "google.colab" in sys.modules:
    repo = next(p for p in ("/content/bioflow_src", "/content/bioflow", "/content/drive/MyDrive/bioflow") if Path(p).exists())
    sys.path.insert(0, repo)
    if not os.environ.get("BIOFLOW_SKIP_INSTALL"):
        import yaml
        from bioflow import methods as _m
        plan_doc = None
        if name:
            cand = base / name / "plan.yaml"
            if not cand.exists() and "/" in name:
                prog, slug = name.split("/", 1)
                cand = base / prog / "topics" / slug / "plan.yaml"
            if cand.exists():
                plan_doc = yaml.safe_load(cand.read_text(encoding="utf-8"))
        subprocess.run(_m.colab_install_command(repo, plan_doc), shell=True, check=True)

from bioflow import draft, plan, recipes  # noqa: E402
from bioflow.project import resolve_topic  # noqa: E402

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
