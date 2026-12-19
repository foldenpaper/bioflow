"""A topic project: folder layout, intake (literature + datasets -> plan), run manifest."""
from __future__ import annotations

import contextlib
import contextvars

import json
import os
import platform
import re
import sys
from datetime import date, datetime, timezone
from importlib import metadata
from pathlib import Path

import pandas as pd

from . import search

LAYOUT = ["data/raw", "data/processed", "results/tables", "results/figures",
          "results/figures/plot_data", "results/figures/scripts", "literature", "report"]
ROOT = Path(__file__).resolve().parent.parent  # the tool repository


# Drive for Desktop root folder name by Windows display language.
_WIN_DRIVE_NAMES = ("My Drive", "我的云端硬盘", "我的雲端硬碟", "マイドライブ", "Mon Drive", "Meine Ablage",
                    "Mi unidad", "Il mio Drive", "Meu Drive")


def _windows_drive_projects(drives: list[str] | None = None, home: Path | None = None) -> Path | None:
    """Locate bioflow_projects in Google Drive for Desktop on Windows.

    Streaming mode mounts Drive as a letter (G:\\My Drive\\...); mirror mode keeps it under
    the user folder (C:\\Users\\<me>\\My Drive\\...). Only the Drive folder names are checked, so
    an unrelated bioflow_projects elsewhere on a disk is never picked.
    """
    if drives is None:
        if sys.platform != "win32":
            return None
        drives = os.listdrives() if hasattr(os, "listdrives") else [
            f"{c}:\\" for c in "DEFGHIJKLMNOPQRSTUVWXYZ" if Path(f"{c}:\\").exists()
        ]
        home = Path.home() if home is None else home
    roots = [Path(r) for r in drives] + ([home] if home is not None else [])
    for root in roots:
        for name in _WIN_DRIVE_NAMES:
            cand = root / name / "bioflow_projects"
            try:
                if cand.is_dir():
                    return cand
            except OSError:
                continue
    return None


def default_base() -> Path:
    """Projects live OUTSIDE the tool repo: $BIOFLOW_PROJECTS, else Drive on Colab, else the
    Google Drive for Desktop mirror on Mac or Windows (MyDrive/bioflow_projects), else ~/bioflow_projects."""
    if os.environ.get("BIOFLOW_PROJECTS"):
        return Path(os.environ["BIOFLOW_PROJECTS"])
    drive = Path("/content/drive/MyDrive")
    if drive.exists():
        return drive / "bioflow_projects"
    mirror = sorted(Path.home().glob("Library/CloudStorage/GoogleDrive-*/*/bioflow_projects"))
    if mirror:
        return mirror[0]
    win_drive = _windows_drive_projects()
    if win_drive:
        return win_drive
    return Path.home() / "bioflow_projects"


def slugify(text: str) -> str:
    s = re.sub(r"[^\w]+", "_", text.strip().lower(), flags=re.UNICODE).strip("_")
    return s[:60] or "project"


def init_project(topic: str, base: str | Path | None = None) -> Path:
    from .locate import locate
    base = Path(base) if base else default_base()
    if base.resolve().is_relative_to(ROOT.resolve()):
        raise ValueError(f"projects must live outside the tool repository ({ROOT}); "
                         "set BIOFLOW_PROJECTS or pass base=")
    pid = slugify(topic)
    root = locate(base, pid, must_exist=False)  # a project moved into a group folder is reused, not re-created
    for d in LAYOUT:
        (root / d).mkdir(parents=True, exist_ok=True)
    meta = root / "project.json"
    if not meta.exists():
        meta.write_text(json.dumps({
            "id": pid,
            "topic": topic,
            "created": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "status": "intake",
        }, ensure_ascii=False, indent=2), encoding="utf-8")
    return root


_OUTPUT_GROUP = contextvars.ContextVar("bioflow_output_group", default="")


@contextlib.contextmanager
def output_group(name: str | None):
    """Write tables and plot data of the enclosed steps under a subfolder (one per dataset),
    so two datasets in one project never overwrite each other's results.
    methods.run(..., dataset=...) opens this group for you."""
    token = _OUTPUT_GROUP.set(str(name) if name else "")
    try:
        yield
    finally:
        _OUTPUT_GROUP.reset(token)


def grouped(name: str) -> str:
    """'<group>/<name>' inside an output_group, else name."""
    g = _OUTPUT_GROUP.get()
    return f"{g}/{name}" if g else name


def table_path(project: str | Path, name: str) -> Path:
    """results/tables/[<dataset>/]<name>.csv inside a project (created if needed)."""
    p = Path(project) / "results" / "tables" / f"{grouped(name)}.csv"
    p.parent.mkdir(parents=True, exist_ok=True)
    from . import provenance
    provenance.expect_table(project, p)
    return p


def write_manifest(project: str | Path, seed: int, packages=None, extra: dict | None = None) -> Path:
    packages = packages or ["scanpy", "anndata", "squidpy", "decoupler", "liana",
                            "pandas", "numpy", "matplotlib", "bioflow"]
    versions = {}
    for p in packages:
        try:
            versions[p] = metadata.version(p)
        except metadata.PackageNotFoundError:
            continue
    from . import __version__
    versions["bioflow"] = __version__  # the source tree, not a stale installed copy
    out = Path(project) / "results" / "run_manifest.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({
        "time": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "seed": seed,
        "packages": versions,
        "code": _code_version(),
        **(extra or {}),
    }, indent=2), encoding="utf-8")
    return out


def _code_version() -> dict:
    from .provenance import code_version
    return code_version()


TEMPLATES = Path(__file__).resolve().parent / "templates"


def _paper_lines(papers) -> str:
    if not papers:
        return "_No results._"
    return "\n".join(f"- {p.authors} ({p.year}). {p.title}. *{p.journal}*. "
                     f"[PMID {p.pmid}]({p.url})" + (f" doi:{p.doi}" if p.doi else "")
                     for p in papers)


def run_intake(topic: str, query: str, modalities=("scRNA-seq", "snRNA-seq", "spatial"),
               organisms=("Homo sapiens", "Mus musculus"), base=None,
               n_reviews: int = 10, n_recent: int = 20, require_any=None) -> Path:
    """Create the project folder and fill literature/, data/datasets.csv and analysis_plan.md."""
    root = init_project(topic, base)

    reviews = search.search_pubmed(query, n_reviews, years=5, reviews_only=True)
    omics_q = f"({query}) AND (single-cell OR single-nucleus OR spatial transcriptomics)"
    recent = search.search_pubmed(omics_q, n_recent, years=3, sort="pub_date")
    (root / "literature" / "papers.json").write_text(json.dumps(
        {"query": query, "reviews": [p.to_dict() for p in reviews],
         "recent_omics": [p.to_dict() for p in recent]}, ensure_ascii=False, indent=2),
        encoding="utf-8")

    geo = search.discover(query, modalities, organisms)
    df = pd.DataFrame([g.to_dict() for g in geo])
    if not df.empty:
        df["pubmed_ids"] = df["pubmed_ids"].apply(lambda x: ";".join(x))
        # GEO full-text search is loose (e.g. "liver" in a kidney study's summary).
        # Flag series whose title/summary do not mention any required term.
        if require_any:
            pat = "|".join(re.escape(t) for t in require_any)
            text = df["title"] + " " + df["summary"]
            df["on_topic"] = text.str.contains(pat, case=False, regex=True)
        else:
            df["on_topic"] = True
        df = df.sort_values(["on_topic", "modality", "n_samples"], ascending=[False, True, False])
    df.to_csv(root / "data" / "datasets.csv", index=False)

    off = df[~df["on_topic"]] if not df.empty else df
    df = df[df["on_topic"]] if not df.empty else df
    if df.empty:
        table = "_No GEO series found. Broaden the query._"
    else:
        cols = ["accession", "modality", "organism", "n_samples", "date", "title"]
        rows = [f"| [{r.accession}]({r.url}) | {r.modality} | {r.organism} | {r.n_samples} | "
                f"{r.date} | {r.title[:90]} |" for r in df.itertuples()]
        table = "| " + " | ".join(cols) + " |\n|" + "---|" * len(cols) + "\n" + "\n".join(rows)

    tpl = (TEMPLATES / "plan.md").read_text(encoding="utf-8")
    plan = (tpl.replace("{{TOPIC}}", topic).replace("{{QUERY}}", query)
               .replace("{{DATE}}", date.today().isoformat())
               .replace("{{REVIEWS}}", _paper_lines(reviews))
               .replace("{{RECENT}}", _paper_lines(recent))
               .replace("{{DATASETS}}", table)
               .replace("{{N_DATASETS}}", str(len(df)))
               .replace("{{OFF_TOPIC}}", ", ".join(off["accession"]) if len(off) else "none"))
    out = root / "plan.md"
    out.write_text(plan, encoding="utf-8")
    _seed_notebook(root, df)
    return out


def _seed_notebook(root: Path, df: pd.DataFrame) -> None:
    """Project notebook: candidate datasets from intake, a todo to approve the plan."""
    from . import notebook
    first = not (root / "todo.md").exists()
    items = [{"id": r.accession, "title": r.title, "modality": r.modality, "organism": r.organism,
              "samples": int(r.n_samples) if pd.notna(r.n_samples) else None, "design": "",
              "source": "GEO", "url": r.url, "role": "", "status": "candidate", "notes": ""}
             for r in df.itertuples()] if not df.empty else []
    notebook.init_notebook(root, items)
    known = {str(d["id"]) for d in notebook.read_datasets(root)}
    for it in items:  # a re-run of intake adds new hits but keeps the user's edits
        if it["id"] not in known:
            notebook.upsert_dataset(root, it["id"], **{k: v for k, v in it.items() if k != "id"})
    notebook.log(root, f"课题拆解完成：{len(items)} 个候选数据集写入 datasets.yaml")
    if first:
        notebook.add_todo(root, "审阅 plan.md，确定主数据集和验证集（在台账里填 role）", important=True)


# ---------------------------------------------------------------- programs and sub-topics
# A big project ("program") can hold many small topics. The program folder keeps what they
# share: the research question, datasets.yaml, data/processed (the shared processed objects,
# see bioflow.shared) and the shared decisions (sample, QC and design choices). Each topic lives
# in <program>/topics/<slug>/ with its own question, plan.yaml, progress.md, todo.md,
# decisions.yaml, results/ and report/. Every existing project is a program whose own
# plan/progress is its main topic, so nothing has to be migrated.
TOPICS = "topics"
TOPIC_LAYOUT = ["results/tables", "results/figures", "results/figures/plot_data",
                "results/figures/scripts", "literature", "report"]


def _is_project_dir(p: Path) -> bool:
    from .locate import is_project_dir
    return is_project_dir(p)


def program_of(path) -> Path:
    """The program folder a topic belongs to; a program (or a plain project) is its own."""
    p = Path(path)
    if p.parent.name == TOPICS and _is_project_dir(p.parent.parent):
        return p.parent.parent
    return p


def is_subtopic(path) -> bool:
    return program_of(path) != Path(path)


def topic_id(path) -> str:
    """'<program id>' for a program's main topic, '<program id>/<slug>' for a sub-topic. A program's
    ID is `id` in its project.json (else its folder name), so it survives moving or renaming the
    folder (bioflow.locate)."""
    from .locate import read_id
    p = Path(path)
    return f"{read_id(p.parent.parent)}/{p.name}" if is_subtopic(p) else read_id(p)


def resolve_topic(base, tid: str) -> Path:
    """Folder of a topic id from topic_id() (also what BIOFLOW_PROJECT names on Colab).
    '<program>/topics/<slug>' (the relative folder) is accepted too. The program is found wherever
    it sits under base (group folders included, bioflow.locate); an unknown program gives the flat
    place base/<program> where a new one would go. Two folders with one ID raise
    DuplicateProjectError."""
    from .locate import locate
    parts = [x for x in str(tid).strip("/").split("/") if x]
    if len(parts) == 3 and parts[1] == TOPICS:  # the folder path form <program>/topics/<slug>
        parts = [parts[0], parts[2]]
    if not parts or len(parts) > 2 or any(x in (".", "..") for x in parts):
        raise ValueError(f"bad topic id {tid!r}")
    try:
        prog = locate(base, parts[0], must_exist=False)
    except ValueError as e:
        raise ValueError(f"bad topic id {tid!r}") from e
    return prog if len(parts) == 1 else prog / TOPICS / parts[1]


def projects_base(path) -> Path:
    """The projects base (bioflow_projects) that holds a project or topic folder, through any
    group folders."""
    prog = program_of(Path(path))
    for anc in prog.parents:
        if (anc / "_index.json").is_file() or (anc / "_runs").is_dir() or (anc / "_library").is_dir():
            return anc
    try:
        b = default_base()
        if prog.resolve().is_relative_to(b.resolve()):
            return b
    except OSError:
        pass
    return prog.parent


def read_meta(path) -> dict:
    f = Path(path) / "project.json"
    return json.loads(f.read_text(encoding="utf-8")) if f.exists() else {}


def list_subtopics(program) -> list[Path]:
    d = Path(program) / TOPICS
    if not d.exists():
        return []
    return sorted(p for p in d.iterdir() if not p.name.startswith((".", "_")) and _is_project_dir(p))


def new_topic(program, question: str, slug: str | None = None, datasets=None,
              derived_from: str | None = None, result: str | None = None, note: str = "") -> Path:
    """Start a sub-topic under a program.

    The topic's plan.yaml starts as a copy of the source plan (the topic it is derived from, else
    the program's own plan.yaml), limited to `datasets` when given, with status draft. Changing a
    method there only affects this topic; steps whose settings stay the same reuse the program's
    processed data instead of recomputing (bioflow.shared). `derived_from` (a topic id inside the
    same program) and `result` (a file under that topic, e.g. results/tables/GSE1/de_Neutrophil.csv)
    record where the question came from.
    """
    import yaml
    from . import notebook as nb

    program = program_of(program)
    if not _is_project_dir(program):
        raise FileNotFoundError(f"no project at {program}")
    root = program / TOPICS / slugify(slug or question)
    if root.exists():
        raise FileExistsError(f"topic {topic_id(root)} exists")
    src = program
    if derived_from:
        pid = topic_id(program)
        src = resolve_topic(projects_base(program), derived_from if "/" in derived_from or derived_from == pid
                            else f"{pid}/{derived_from}")
        if program_of(src) != program or not src.exists():
            raise ValueError(f"{derived_from!r} is not a topic of {program.name}")
    origin = None
    if derived_from or result:
        origin = {"topic": topic_id(src), "result": result or "", "note": note}
        if result and not (src / result).exists():
            raise FileNotFoundError(f"{result} not found in {topic_id(src)}")
    for d in TOPIC_LAYOUT:
        (root / d).mkdir(parents=True, exist_ok=True)
    meta = {"topic": question, "kind": "topic", "parent": topic_id(program),
            "created": datetime.now(timezone.utc).isoformat(timespec="seconds"), "status": "planning"}
    if origin:
        meta["derived_from"] = origin
    (root / "project.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")

    plan_f = src / "plan.yaml"
    if plan_f.exists():
        plan = yaml.safe_load(plan_f.read_text(encoding="utf-8")) or {}
        blocks = plan.get("datasets", [])
        if datasets:
            want = set(datasets)
            missing = want - {b.get("id") for b in blocks}
            if missing:
                raise ValueError(f"not in {topic_id(src)}'s plan: {sorted(missing)}")
            blocks = [b for b in blocks if b.get("id") in want]
        plan.update(topic=question, status="draft", hypothesis=[], datasets=blocks,
                    inherits={"from": topic_id(src), "datasets": [b.get("id") for b in blocks]})
        (root / "plan.yaml").write_text(yaml.safe_dump(plan, sort_keys=False, allow_unicode=True, width=100),
                                        encoding="utf-8")
    nb.init_notebook(root)
    nb.log(root, "建立小课题" + (f"，派生自 {origin['topic']}" + (f" 的 {origin['result']}" if origin["result"] else "")
                               if origin else ""))
    nb.add_todo(root, "审阅 plan.yaml：写下本课题的假设（hypothesis），确认后开跑", important=True)
    nb.log(program, f"新建小课题 {topic_id(root)}：{question}")
    return root
