"""Command line: python -m bioflow <command> ..."""
from __future__ import annotations

import argparse
import json
import sys

from . import methods, report, search
from .project import run_intake


def main(argv=None):
    ap = argparse.ArgumentParser(prog="bioflow")
    sub = ap.add_subparsers(dest="cmd", required=True)

    a = sub.add_parser("status", help="fast 1-second read-only snapshot of all projects or one project")
    a.add_argument("project", nargs="?", default=None, help="project name, topic slug, or path (omit for workspace overview)")
    a.add_argument("--base", default=None)
    a.add_argument("--live-colab", action="store_true", help="query live `colab sessions` (adds ~5-8s network call)")
    a.add_argument("--json", action="store_true")

    a = sub.add_parser("synthesize", help="meta-analysis across matched independent cohorts")
    a.add_argument("project")
    a.add_argument("--orthologs", help="one-to-one mouse,human CSV mapping")

    a = sub.add_parser("intake", help="literature + dataset discovery -> plan.md")
    a.add_argument("topic")
    a.add_argument("--query", required=True, help="PubMed/GEO query, English")
    a.add_argument("--require", nargs="*", help="dataset must mention one of these terms, e.g. liver hepat")
    a.add_argument("--modalities", nargs="*", default=["scRNA-seq", "snRNA-seq", "spatial", "bulk"],
                   help="GEO searches to run: scRNA-seq snRNA-seq spatial bulk")
    a.add_argument("--base", default=None, help="projects folder outside the tool repo (default: $BIOFLOW_PROJECTS, Drive, or ~/bioflow_projects)")

    a = sub.add_parser("pubmed")
    a.add_argument("query")
    a.add_argument("-n", type=int, default=10)
    a.add_argument("--years", type=int, default=5)
    a.add_argument("--reviews", action="store_true")

    a = sub.add_parser("geo")
    a.add_argument("query")
    a.add_argument("--modality", choices=list(search.MODALITY_QUERY))
    a.add_argument("--organism")
    a.add_argument("-n", type=int, default=20)

    a = sub.add_parser("methods", help="list or search method cards")
    a.add_argument("--modality")
    a.add_argument("--slot")
    a.add_argument("--keyword")
    a.add_argument("--status", choices=["draft", "contract", "verified"])
    a.add_argument("--check", action="store_true", help="validate all cards")

    a = sub.add_parser("adhoc", help="temporary ad-hoc code (<topic>/adhoc/<step>/run.py) and card promotion")
    asub = a.add_subparsers(dest="acmd", required=True)
    b = asub.add_parser("init", help="scaffold an ad-hoc step script and attach card: adhoc to plan.yaml")
    b.add_argument("project"); b.add_argument("step"); b.add_argument("--slot", required=True)
    b.add_argument("--modality", nargs="+", default=["scRNA-seq"]); b.add_argument("--title", default="")
    b.add_argument("--dataset", default=None); b.add_argument("--no-plan", action="store_true")
    b = asub.add_parser("list", help="list ad-hoc steps in a project")
    b.add_argument("project")
    b = asub.add_parser("test", help="run toydata smoke test (or --bench) on an ad-hoc step")
    b.add_argument("project"); b.add_argument("step"); b.add_argument("--modality", default=None)
    b.add_argument("--bench", action="store_true", help="run local bench_check.py CASES")
    b = asub.add_parser("promote", help="promote a benchmarked ad-hoc script into learn/inbox/ as a draft card")
    b.add_argument("project"); b.add_argument("step"); b.add_argument("--id", dest="card_id", default=None)
    b.add_argument("--why", default=""); b.add_argument("--citation", default="")
    b.add_argument("--doi", default=""); b.add_argument("--pmid", default=""); b.add_argument("--repo", default="")

    a = sub.add_parser("bench", help="score method cards on data with a known answer (methods/<id>/scores.json)")
    a.add_argument("cards", nargs="*", help="card ids (default: every card with a benchmark)")
    a.add_argument("--tier", default="toy,trap", help="comma list of toy, trap, public (public downloads data: Colab)")
    a.add_argument("--list", action="store_true", help="show each card's benchmark coverage and latest grade")
    a.add_argument("--dry", action="store_true", help="run but do not write scores.json")

    a = sub.add_parser("report", help="create report.md or check its numbers")
    a.add_argument("project")
    a.add_argument("--title")
    a.add_argument("--check", action="store_true")

    a = sub.add_parser("notebook", help="open the project notebook web view (localhost or Tailscale)")
    a.add_argument("--base", default=None, help="projects folder (default: $BIOFLOW_PROJECTS, Drive, ~/bioflow_projects)")
    a.add_argument("--port", type=int, default=8765)
    a.add_argument("--host", default="127.0.0.1", help="bind address: 127.0.0.1 (default), tailscale, 0.0.0.0, or an IP")
    a.add_argument("--tailscale", action="store_true", help="bind Tailscale IPv4 (+ localhost) for phone access without exposing LAN")
    a.add_argument("--token", nargs="?", const="auto", default=None, help="require an access token (non-loopback defaults to auto; pass SECRET to customize)")
    a.add_argument("--no-token", action="store_true", help="allow unauthenticated access on non-loopback host (not recommended)")
    a.add_argument("--readonly", action="store_true", help="disable all edits (POST returns 403)")
    a.add_argument("--no-open", action="store_true", help="do not open a browser")
    a.add_argument("--export", metavar="HTML", help="write a read-only single-file snapshot instead")

    a = sub.add_parser("note", help="update a project's notebook files from the shell")
    nsub = a.add_subparsers(dest="what", required=True)
    b = nsub.add_parser("init"); b.add_argument("project")
    b = nsub.add_parser("step", help="mark a step: note step <project> <dataset> <03|03_annotation> <status>")
    b.add_argument("project"); b.add_argument("dataset"); b.add_argument("step")
    b.add_argument("status", choices=["todo", "running", "done", "failed", "skip"])
    b.add_argument("--method"); b.add_argument("--note")
    b = nsub.add_parser("todo", help="add a todo")
    b.add_argument("project"); b.add_argument("text"); b.add_argument("--due", default="")
    b.add_argument("--important", action="store_true")
    b = nsub.add_parser("dataset", help="add or update a ledger entry")
    b.add_argument("project"); b.add_argument("id")
    for f in ["title", "modality", "organism", "design", "source", "url", "role", "status", "notes"]:
        b.add_argument(f"--{f}")
    b.add_argument("--samples", type=int)
    b = nsub.add_parser("sync", help="bring projects back from Colab: copy results, merge notebook files")
    b.add_argument("src", help="folder holding the unpacked project folders (e.g. from out.tgz)")
    b.add_argument("dst", nargs="?", default=None, help="projects folder (default: $BIOFLOW_PROJECTS etc.)")
    b = nsub.add_parser("log", help="append a free-text line to the run log")
    b.add_argument("project"); b.add_argument("message")

    a = sub.add_parser("profile", help="GEO series, PRIDE project (PXD…) or Metabolomics Workbench study (ST…): design, replicates, files, score")
    a.add_argument("gse", nargs="+")
    a.add_argument("--organism")
    a.add_argument("--sheet", metavar="DIR", help="also write <gse>_<modality>_samplesheet.csv here")

    a = sub.add_parser("plan", help="draft plan.yaml from GEO series, or check it")
    a.add_argument("project")
    a.add_argument("--gse", nargs="*", default=[])
    a.add_argument("--organism")
    a.add_argument("--topic")
    a.add_argument("--check", action="store_true")

    a = sub.add_parser("doctor", help="inspect environment and optional project")
    a.add_argument("--project")
    a.add_argument("--json", action="store_true")
    a = sub.add_parser("cache", help="inspect or prune stage checkpoints")
    a.add_argument("action", choices=["list", "prune"])
    a.add_argument("project")
    a.add_argument("--keep-latest", type=int, default=1)

    a = sub.add_parser("run", help="execute an approved plan.yaml")
    a.add_argument("project")
    a.add_argument("--only", nargs="*", help="dataset ids")
    a.add_argument("--data", help="download cache (default /content/data or ~/bioflow_data)")
    a.add_argument("--quick", action="store_true", help="subsample cells for a smoke test")
    a.add_argument("--force", action="store_true", help="run a plan that is not approved yet (tests)")
    a.add_argument("--report", action="store_true", help="draft report.md afterwards")
    a.add_argument("--resume", action="store_true", help="resume from the deepest matching stage checkpoint")
    a.add_argument("--checkpoint", action="store_true", help="save per-stage checkpoints during prefix execution")
    a.add_argument("--no-reflect", action="store_true", help="skip post-run reflection and auto-retry")

    a = sub.add_parser("reflect", help="independent post-run reflection, quality review, and recurring-lesson proposals")
    a.add_argument("project", nargs="?", help="project folder (omit when using --propose across --base)")
    a.add_argument("--dataset", default=None)
    a.add_argument("--run", dest="run_id", default=None)
    a.add_argument("--propose", action="store_true", help="propose recurring causes (>=2 projects) to learn/inbox/")
    a.add_argument("--base", default=None, help="projects base folder for --propose")
    a.add_argument("--reviewer", default="bioflow.reflect")
    a.add_argument("--json", action="store_true")

    a = sub.add_parser("draft", help="draft report.md from a finished run")
    a.add_argument("project")
    a.add_argument("--title")

    a = sub.add_parser("export", help="report.md -> docx/pdf/html (pandoc)")
    a.add_argument("project")
    a.add_argument("--style", choices=["vancouver", "nature", "cell", "apa"], default="vancouver")
    a.add_argument("--to", default="docx", choices=["docx", "pdf", "html"])

    a = sub.add_parser("decisions", help="list, answer or acknowledge a project's decisions")
    a.add_argument("project")
    a.add_argument("--resolve", nargs=2, metavar=("KEY", "OPTION"), help="answer a decision")
    a.add_argument("--seen", action="store_true", help="mark notices as told to the user")
    a.add_argument("--all", action="store_true", help="print the whole log")

    a = sub.add_parser("gate", help="result checks (replicates, batch, multiple testing, pseudoreplication); re-check from files")
    a.add_argument("project")
    a.add_argument("--dataset", default=None)
    a.add_argument("--json", action="store_true")

    a = sub.add_parser("edits", help="what the user changed in the notebook page since you last read (改前/改后)")
    a.add_argument("project", nargs="?", help="big project or <program>/<slug>; omit for every project")
    a.add_argument("--all", action="store_true", help="the whole log, not only unread entries")
    a.add_argument("--peek", action="store_true", help="show without marking read")
    a.add_argument("--agent", default="agent", help="read marker name (default: agent, shared by all agents)")
    a.add_argument("--json", action="store_true")
    a = sub.add_parser("paper", help="manuscript: draft from the report, read the user's comments, save revisions")
    psub = a.add_subparsers(dest="pcmd", required=True)
    b = psub.add_parser("draft", help="version 1 from report/report.md"); b.add_argument("project")
    b.add_argument("--title"); b.add_argument("--force", action="store_true")
    b = psub.add_parser("comments", help="open comments with the paragraph each sits on"); b.add_argument("project")
    b.add_argument("--all", action="store_true")
    b = psub.add_parser("path", help="file of the current (or --v) version"); b.add_argument("project")
    b.add_argument("--v", type=int)
    b = psub.add_parser("save", help="save a revised file as the next version and close comments")
    b.add_argument("project"); b.add_argument("file")
    b.add_argument("--done", default="", help="comment ids the revision addresses: c1,c2")
    b.add_argument("--wontfix", default="", help="comment ids not followed (give a --reply why)")
    b.add_argument("--reply", action="append", default=[], help='c3="what was changed or why not" (repeatable)')
    b.add_argument("--note", default=""); b.add_argument("--by", default="agent")
    b = psub.add_parser("reply", help="answer one comment"); b.add_argument("project"); b.add_argument("id")
    b.add_argument("text"); b.add_argument("--status", choices=["open", "done", "wontfix"])
    b = psub.add_parser("diff", help="line diff between versions (default: previous vs current)")
    b.add_argument("project"); b.add_argument("a", nargs="?", type=int); b.add_argument("b", nargs="?", type=int)
    b = psub.add_parser("history", help="versions and the comments each addressed"); b.add_argument("project")
    b = psub.add_parser("check", help="numbers, directions, units, open AGENT items, open comments")
    b.add_argument("project")
    b = psub.add_parser("export", help="current version -> docx/pdf/html (pandoc)"); b.add_argument("project")
    b.add_argument("--style", choices=["vancouver", "nature", "cell", "apa"], default="vancouver")
    b.add_argument("--to", default="docx")
    b = psub.add_parser("bundle", help="assemble submission bundle (manuscript, figures, Source Data, checklist)")
    b.add_argument("project"); b.add_argument("--zip", action="store_true")
    b.add_argument("--style", choices=["vancouver", "nature", "cell", "apa"], default="vancouver")
    b = psub.add_parser("cite", help="insert citations (library keys, PMIDs, DOIs) into a paragraph as a new version")
    b.add_argument("project"); b.add_argument("ids", nargs="+")
    b.add_argument("--after", default="", help="cite right after this text; it finds the paragraph")
    b.add_argument("--para", type=int, help="paragraph index (needed only without --after); cites at its end")
    b.add_argument("--by", default="agent")
    a = sub.add_parser("fig", aliases=["figures"], help="figure visual review: list, comments, versions, redraw")
    fsub = a.add_subparsers(dest="fcmd", required=True)
    b = fsub.add_parser("list", help="list figures with version, check, and comment counts")
    b.add_argument("project"); b.add_argument("--json", action="store_true")
    b = fsub.add_parser("comments", help="open figure annotations with spatial region and pixel box")
    b.add_argument("project"); b.add_argument("figure", nargs="?", default=None)
    b.add_argument("--all", action="store_true"); b.add_argument("--json", action="store_true")
    b = fsub.add_parser("save", aliases=["snapshot"], help="snapshot the current figure as the next version and close comments")
    b.add_argument("project"); b.add_argument("figure")
    b.add_argument("--done", default="", help="comment ids addressed: c1,c2")
    b.add_argument("--wontfix", default="", help="comment ids not followed (give a --reply why)")
    b.add_argument("--reply", action="append", default=[], help='c3="what was changed or why not" (repeatable)')
    b.add_argument("--note", default=""); b.add_argument("--by", default="agent")
    b.add_argument("--force", action="store_true")
    b = fsub.add_parser("reply", help="answer one figure comment")
    b.add_argument("project"); b.add_argument("figure"); b.add_argument("id")
    b.add_argument("text"); b.add_argument("--status", choices=["open", "done", "wontfix"])
    b = fsub.add_parser("history", help="archived versions of a figure")
    b.add_argument("project"); b.add_argument("figure")
    b = fsub.add_parser("redraw", help="redraw project figures from plot_data using style.json")
    b.add_argument("project"); b.add_argument("--dataset", default=None); b.add_argument("--style", default=None)
    a = sub.add_parser("refs", help="reference library: add, import, verify, check citations, export BibTeX/RIS, Zotero")
    rsub = a.add_subparsers(dest="rcmd", required=True)
    b = rsub.add_parser("list", help="every entry with its verification"); b.add_argument("project")
    b = rsub.add_parser("add", help="fetch PMIDs / DOIs from PubMed or Crossref (stored as verified)")
    b.add_argument("project"); b.add_argument("ids", nargs="+"); b.add_argument("--found-by", default="bioflow.refs")
    b = rsub.add_parser("import", help="papers.json (default), method cards, or a .bib/.ris file (e.g. from Zotero)")
    b.add_argument("project"); b.add_argument("file", nargs="?"); b.add_argument("--cards", action="store_true")
    b = rsub.add_parser("render", help="render manuscript or report with formatted citations")
    b.add_argument("project"); b.add_argument("--report", action="store_true")
    b.add_argument("--style", choices=["vancouver", "nature", "cell", "apa"], default="vancouver")
    b = rsub.add_parser("verify", help="re-check entries against PubMed/Crossref"); b.add_argument("project")
    b.add_argument("keys", nargs="*"); b.add_argument("--unchecked", action="store_true", help="only entries not verified")
    b = rsub.add_parser("normalize", help="turn PMID/DOI mentions in the paper into [@key] (adds missing ones)")
    b.add_argument("project"); b.add_argument("--report", action="store_true", help="the report instead of the paper")
    b = rsub.add_parser("check", help="citations in the current paper (or --report): real, verified, supported")
    b.add_argument("project"); b.add_argument("--report", action="store_true")
    b = rsub.add_parser("support", help="citing sentences waiting for a judgement, with the abstract")
    b.add_argument("project"); b.add_argument("--report", action="store_true"); b.add_argument("--json", action="store_true")
    b = rsub.add_parser("judge", help="record whether a reference supports the sentence citing it")
    b.add_argument("project"); b.add_argument("key"); b.add_argument("sentence", help="the sentence, or enough words of it")
    b.add_argument("verdict", choices=["supports", "partial", "no"]); b.add_argument("--note", default="")
    b.add_argument("--by", default="agent"); b.add_argument("--report", action="store_true")
    b = rsub.add_parser("export", help="BibTeX or RIS: the whole library or only what a paper cites")
    b.add_argument("project"); b.add_argument("--to", default="bib", choices=["bib", "ris"])
    b.add_argument("--cited", action="store_true", help="only references the current paper cites, in order")
    b.add_argument("--out")
    b = rsub.add_parser("zotero", help="Zotero web API (ZOTERO_API_KEY, ZOTERO_LIBRARY=users/<id>)")
    b.add_argument("action", choices=["push", "pull"]); b.add_argument("project"); b.add_argument("--collection")
    a = sub.add_parser("method", help="switch a plan step to another card: method <project> <dataset> <step> <card|none>")
    a.add_argument("project"); a.add_argument("dataset"); a.add_argument("step"); a.add_argument("card")

    a = sub.add_parser("learn", help="literature watch: screen new papers, review proposed cards and lessons")
    lsub = a.add_subparsers(dest="what")
    b = lsub.add_parser("watch", help="screen PubMed + bioRxiv -> learn/digests/<date>.md")
    b.add_argument("--days", type=int); b.add_argument("--top", type=int, default=25)
    b.add_argument("--source", nargs="*", default=["pubmed", "biorxiv"], choices=["pubmed", "biorxiv"])
    lsub.add_parser("inbox", help="list proposals waiting for review (default)")
    b = lsub.add_parser("accept", help="accept: learn accept card|lesson <id>")
    b.add_argument("kind", choices=["card", "lesson"]); b.add_argument("id"); b.add_argument("--note", default="")
    b = lsub.add_parser("reject", help="reject: learn reject card|lesson <id> --reason ...")
    b.add_argument("kind", choices=["card", "lesson"]); b.add_argument("id"); b.add_argument("--reason", default="")
    b = lsub.add_parser("propose-lesson", help="queue a lesson for review in learn/inbox (never edits LESSONS.md)")
    b.add_argument("text"); b.add_argument("--why", required=True); b.add_argument("--applies-to", required=True)
    b.add_argument("--source", required=True, help="run id, file:line, DOI or PMID the lesson rests on")
    b.add_argument("--found-by", required=True); b.add_argument("--id", dest="lid", default=None)
    b.add_argument("--origin", default="agent"); b.add_argument("--supersedes", default=None,
                   help="lesson id (bioflow memory lessons) or exact LESSONS.md line this one replaces")
    lsub.add_parser("check", help="validate the inbox")
    lsub.add_parser("window", help="date window the next search must cover (since last run, 3-day overlap)")
    b = lsub.add_parser("seen", help="which DOIs / PMIDs / titles were already screened")
    b.add_argument("items", nargs="+")
    b = lsub.add_parser("ingest", help="record an agent's search results (JSON list), dedupe, cross-check for misses")
    b.add_argument("file"); b.add_argument("--found-by", required=True, help="e.g. 'Antigravity (Gemini + Google Search)'")
    b.add_argument("--no-crosscheck", action="store_true")

    a = sub.add_parser("topic", help="sub-topics of a big project: topic new <program> <question> | topic list <program>")
    tsub = a.add_subparsers(dest="what", required=True)
    b = tsub.add_parser("new", help="start a sub-topic; its plan starts as a copy of the source plan")
    b.add_argument("program", help="the big project's folder")
    b.add_argument("question", help="the sub-topic's own question")
    b.add_argument("--slug", default=None, help="folder name (default: from the question)")
    b.add_argument("--datasets", nargs="*", default=None, help="dataset blocks to take over (default: all)")
    b.add_argument("--from", dest="source", default=None, help="topic it is derived from (slug or <program>/<slug>)")
    b.add_argument("--result", default=None, help="result file in that topic it starts from, e.g. results/tables/GSE1/de_Neutrophil.csv")
    b.add_argument("--note", default="", help="why this topic follows from that result")
    b = tsub.add_parser("list", help="the topics of a big project and the shared processed data")
    b.add_argument("program")

    a = sub.add_parser("baidu", help="pull files from Baidu Netdisk to Google Drive via Colab CPU (zero local traffic)")
    bsub = a.add_subparsers(dest="bcmd", required=True)
    b = bsub.add_parser("check", help="check colab CLI, Baidu credentials, and rclone.conf")
    b.add_argument("--remote", default=None)
    b = bsub.add_parser("setup", help="save Baidu Netdisk BDUSS/STOKEN or cookies to ~/.config/bioflow/baidu.json")
    b.add_argument("--bduss")
    b.add_argument("--stoken")
    b.add_argument("--cookies")
    b.add_argument("--svip", action=argparse.BooleanOptionalAction, default=None)
    b.add_argument("--remote")
    b.add_argument("--dest-root")
    b = bsub.add_parser("ls", help="list a Baidu Netdisk folder via Colab CPU")
    b.add_argument("path", nargs="?", default="/")
    b.add_argument("--session", default="bf_baidu")
    b.add_argument("--keep", action="store_true")
    b = bsub.add_parser("pull", help="pull Baidu Netdisk file/folder to Google Drive via Colab CPU")
    b.add_argument("src", help="Baidu Netdisk path, e.g. /小鼠肝损伤bulk/result_全样本")
    b.add_argument("dst", nargs="?", default=None, help="Google Drive folder/path (default: bioflow_baidu/<src>)")
    b.add_argument("--remote", default=None)
    b.add_argument("--session", default="bf_baidu")
    b.add_argument("--svip", action=argparse.BooleanOptionalAction, default=None)
    b.add_argument("--parallel", type=int, default=None)
    b.add_argument("--max-load", type=int, default=None)
    b.add_argument("--batch-gb", type=float, default=15.0)
    b.add_argument("--include", action="append", default=[])
    b.add_argument("--exclude", action="append", default=[])
    b.add_argument("--dry-run", action="store_true")
    b.add_argument("--overwrite", action="store_true")
    b.add_argument("--keep", action="store_true")
    b.add_argument("--log", default=None)

    a = sub.add_parser("trace", help="where a figure or table came from: plot data, step, parameters, inputs, run")
    a.add_argument("project"); a.add_argument("file", help="path inside the project, e.g. results/figures/Figure_X.png")
    a.add_argument("--json", action="store_true")

    a = sub.add_parser("memory", help="rebuildable FTS5 memory index over bioflow files and stale lesson pruning")
    msub = a.add_subparsers(dest="mcmd", required=True)
    b = msub.add_parser("index", help="build or rebuild the SQLite FTS5 index from files on disk")
    b.add_argument("--base", default=None); b.add_argument("--db", default=None)
    b.add_argument("--force", action="store_true", help="force full rebuild instead of incremental scope sync")
    b.add_argument("--json", action="store_true")
    for name in ("ask", "search"):
        b = msub.add_parser(name, help="full-text search with source_file:line provenance")
        b.add_argument("query")
        b.add_argument("--kind", default=None); b.add_argument("--project", default=None)
        b.add_argument("-n", "--limit", type=int, default=8)
        b.add_argument("--base", default=None); b.add_argument("--db", default=None)
        b.add_argument("--no-log", action="store_true"); b.add_argument("--json", action="store_true")
    b = msub.add_parser("brief", help="start-of-task recall: top lessons, rules, cards and past runs for a query")
    b.add_argument("query"); b.add_argument("-n", "--limit", type=int, default=6)
    b.add_argument("--project", default=None, help="limit project scan/hits to one project plus repo rules/lessons")
    b.add_argument("--repo-only", action="store_true", help="search only repo rules, LESSONS.md, skills and method cards (skips Drive scan)")
    b.add_argument("--base", default=None); b.add_argument("--db", default=None)
    b = msub.add_parser("dream", help="weekly memory review: queue lesson proposals, write learn/dreams/<date>.md")
    b.add_argument("--days", type=int, default=7); b.add_argument("--stale-days", type=int, default=90)
    b.add_argument("--private", nargs="*", default=None,
                   help="agent-private memory folders to scan (default: ~/.claude/projects/*bioflow*/memory)")
    b.add_argument("--no-propose", action="store_true", help="report only, queue nothing")
    b.add_argument("--base", default=None); b.add_argument("--json", action="store_true")
    b = msub.add_parser("card", help="cross-project usage, failures and reflections for one method card")
    b.add_argument("card_id"); b.add_argument("--base", default=None); b.add_argument("--db", default=None); b.add_argument("--json", action="store_true")
    b = msub.add_parser("lessons", help="check LESSONS.md usage and propose pruning long-unused entries")
    b.add_argument("--days", type=int, default=90); b.add_argument("--stale", action="store_true")
    b.add_argument("--propose-prune", action="store_true"); b.add_argument("--base", default=None); b.add_argument("--json", action="store_true")
    b = msub.add_parser("cite-lesson", help="record a hit/citation for a LESSONS.md entry")
    b.add_argument("lesson_id"); b.add_argument("--project", default=""); b.add_argument("--note", default="")
    b = msub.add_parser("status", help="show memory index status")
    b.add_argument("--db", default=None); b.add_argument("--json", action="store_true")
    a = sub.add_parser("repro", help="reproducibility: runs, environment check, compare two runs, rerun")
    rsub = a.add_subparsers(dest="rcmd", required=True)
    b = rsub.add_parser("runs", help="recorded runs, newest first"); b.add_argument("project")
    b = rsub.add_parser("show", help="one run: environment, steps, inputs, outputs")
    b.add_argument("project"); b.add_argument("run", nargs="?")
    b = rsub.add_parser("env", help="environment now versus the one a run used (default: latest)")
    b.add_argument("project"); b.add_argument("run", nargs="?")
    b = rsub.add_parser("compare", help="do two runs give the same results?")
    b.add_argument("project"); b.add_argument("a"); b.add_argument("b", nargs="?", help="default: the newest other run")
    b = rsub.add_parser("rerun", help="run a recorded plan again with its seed and settings, then compare")
    b.add_argument("project"); b.add_argument("run", nargs="?"); b.add_argument("--data")

    a = sub.add_parser("library", aliases=["lib"], help="user resource library (_library/: gene sets, papers, protocols)")
    libsub = a.add_subparsers(dest="libcmd", required=True)
    b = libsub.add_parser("list", help="list resources in _library/")
    b.add_argument("--kind", default=None); b.add_argument("--tag", default=None)
    b.add_argument("--base", default=None); b.add_argument("--json", action="store_true")
    b = libsub.add_parser("add", help="import a .zip, folder, or file into _library/")
    b.add_argument("path"); b.add_argument("--id", dest="rid", default=None)
    b.add_argument("--title", default=None); b.add_argument("--kind", default=None)
    b.add_argument("--organism", default=None); b.add_argument("--tags", default="")
    b.add_argument("--desc", default=""); b.add_argument("--geneset-file", default=None)
    b.add_argument("--overwrite", action="store_true"); b.add_argument("--base", default=None)
    b = libsub.add_parser("refresh", help="rescan _library/<id>/files/ and rebuild genesets/meta")
    b.add_argument("id"); b.add_argument("--title", default=None); b.add_argument("--kind", default=None)
    b.add_argument("--organism", default=None); b.add_argument("--tags", default=None)
    b.add_argument("--desc", default=None); b.add_argument("--source", default=None)
    b.add_argument("--geneset-file", default=None); b.add_argument("--base", default=None)
    b = libsub.add_parser("show", help="show resource metadata, gene sets, and files")
    b.add_argument("id"); b.add_argument("--base", default=None); b.add_argument("--json", action="store_true")
    b = libsub.add_parser("sets", help="list gene sets inside a resource")
    b.add_argument("id"); b.add_argument("--base", default=None); b.add_argument("--json", action="store_true")
    b = libsub.add_parser("search", help="search genes, gene-set names, or resource metadata")
    b.add_argument("query"); b.add_argument("--id", dest="rid", default=None)
    b.add_argument("--base", default=None); b.add_argument("--json", action="store_true")
    b = libsub.add_parser("update", help="update resource metadata or README.md")
    b.add_argument("id"); b.add_argument("--title", default=None); b.add_argument("--kind", default=None)
    b.add_argument("--organism", default=None); b.add_argument("--tags", default=None)
    b.add_argument("--desc", default=None); b.add_argument("--readme-file", default=None)
    b.add_argument("--base", default=None)
    b = libsub.add_parser("export", help="export or show path to genesets.gmt")
    b.add_argument("id"); b.add_argument("--out", default=None); b.add_argument("--base", default=None)
    b = libsub.add_parser("remove", help="delete a resource from _library/")
    b.add_argument("id"); b.add_argument("--base", default=None)

    a = sub.add_parser("cosci", aliases=["workbench"],
                       help="Co-Scientist Workbench: hypothesis generation, critique, Elo tournament, evolution & steering")
    csub = a.add_subparsers(dest="ccmd", required=True)
    b = csub.add_parser("init", help="initialize Co-Scientist Workbench for a project/topic")
    b.add_argument("project"); b.add_argument("--goal", default="")
    b.add_argument("--effort", choices=["quick", "standard", "deep"], default="standard")
    b.add_argument("--tier", choices=["auto", "local", "colab"], default="auto")
    b.add_argument("--constraint", action="append", default=None)
    b.add_argument("--focus", action="append", default=None)
    b.add_argument("--avoid", action="append", default=None)
    b = csub.add_parser("status", help="show leaderboard, steering, clusters & empirical checks")
    b.add_argument("project"); b.add_argument("--json", action="store_true")
    b = csub.add_parser("steer", help="update steering goal, effort, constraints or add a wet-lab note")
    b.add_argument("project"); b.add_argument("--goal", default=None)
    b.add_argument("--effort", choices=["quick", "standard", "deep"], default=None)
    b.add_argument("--tier", choices=["auto", "local", "colab"], default=None)
    b.add_argument("--constraint", action="append", default=None)
    b.add_argument("--focus", action="append", default=None)
    b.add_argument("--avoid", action="append", default=None)
    b.add_argument("--note", default=None, help="add a timestamped collaborator steering directive")
    b.add_argument("--role", choices=["user", "wet_lab", "computational", "pi", "agent"], default="wet_lab")
    b.add_argument("--by", default="user")
    b = csub.add_parser("add", help="add a structured hypothesis with inline citations and testable predictions")
    b.add_argument("project"); b.add_argument("--title", required=True); b.add_argument("--statement", required=True)
    b.add_argument("--mechanism", default=""); b.add_argument("--genes", default="")
    b.add_argument("--pathways", default=""); b.add_argument("--cell-types", dest="cell_types", default="")
    b.add_argument("--predict", action="append", default=[],
                   help="gene:SYM:up[:CellType] | fraction:CellType:up | pathway:NAME:up | free-text assay")
    b.add_argument("--cite", action="append", default=[], help="library citation key(s)")
    b.add_argument("--evidence", action="append", default=[], help="results/tables/... or results/figures/... or note")
    b.add_argument("--by", default="generation_agent"); b.add_argument("--json", action="store_true")
    b = csub.add_parser("seed", help="auto-seed data-driven starter hypotheses from results/tables & literature")
    b.add_argument("project"); b.add_argument("-n", type=int, default=4); b.add_argument("--json", action="store_true")
    b = csub.add_parser("review", help="record a Reflection Agent / human peer review (1-5 scores)")
    b.add_argument("project"); b.add_argument("id")
    b.add_argument("--novelty", type=float, required=True); b.add_argument("--plausibility", type=float, required=True)
    b.add_argument("--testability", type=float, required=True); b.add_argument("--grounding", type=float, required=True)
    b.add_argument("--verdict", choices=["strong", "revise", "weak", "reject"], default="revise")
    b.add_argument("--strength", action="append", default=[]); b.add_argument("--weakness", action="append", default=[])
    b.add_argument("--flaw", action="append", default=[]); b.add_argument("--suggestion", action="append", default=[])
    b.add_argument("--evidence", action="append", default=[]); b.add_argument("--reviewer", default="reflection_agent")
    b = csub.add_parser("proximity", help="compute Proximity Agent similarity graph and clusters")
    b.add_argument("project"); b.add_argument("--threshold", type=float, default=0.28); b.add_argument("--json", action="store_true")
    b = csub.add_parser("match", help="suggest optimal Swiss/proximity-aware pairwise matchups")
    b.add_argument("project"); b.add_argument("-n", type=int, default=3); b.add_argument("--json", action="store_true")
    b = csub.add_parser("debate", help="record a pairwise tournament debate and update Elo ratings")
    b.add_argument("project"); b.add_argument("a"); b.add_argument("b")
    b.add_argument("--winner", required=True, help="winning hypothesis ID or 'draw'")
    b.add_argument("--rationale", required=True); b.add_argument("--diff", action="append", default=[])
    b.add_argument("--evidence", action="append", default=[]); b.add_argument("--judge", default="ranking_agent")
    b = csub.add_parser("evolve", help="create an evolved hypothesis from one or more parent hypotheses")
    b.add_argument("project"); b.add_argument("parents", nargs="+")
    b.add_argument("--mode", choices=["refine", "combine", "contrast"], default="refine")
    b.add_argument("--title", required=True); b.add_argument("--statement", required=True)
    b.add_argument("--mechanism", default=""); b.add_argument("--genes", default=None)
    b.add_argument("--pathways", default=None); b.add_argument("--cell-types", dest="cell_types", default=None)
    b.add_argument("--predict", action="append", default=None); b.add_argument("--cite", action="append", default=[])
    b.add_argument("--evidence", action="append", default=[]); b.add_argument("--by", default="evolution_agent")
    b = csub.add_parser("verify", help="empirically verify hypotheses against results/tables and results/summary")
    b.add_argument("project"); b.add_argument("--id", dest="hid", default=None)
    b.add_argument("--padj", type=float, default=0.05); b.add_argument("--json", action="store_true")
    b = csub.add_parser("auto-tournament", help="run deterministic empirical/review-grounded ranking matches")
    b.add_argument("project"); b.add_argument("-n", type=int, default=None); b.add_argument("--json", action="store_true")
    b = csub.add_parser("meta-review", help="draft or save Meta-Review Agent synthesis")
    b.add_argument("project"); b.add_argument("--draft", action="store_true")
    b.add_argument("--file", default=None); b.add_argument("--text", default=None)
    b = csub.add_parser("brief", help="emit structured prompt context for one of the 6 Co-Scientist roles")
    b.add_argument("project"); b.add_argument("role", choices=["generate", "reflect", "proximity", "rank", "evolve", "meta_review"])
    b.add_argument("--json", action="store_true")
    b = csub.add_parser("promote", help="promote winning hypothesis predictions into plan.yaml")
    b.add_argument("project"); b.add_argument("id")
    b = csub.add_parser("spawn", help="spawn a BioFlow sub-topic to computationally test a hypothesis")
    b.add_argument("project"); b.add_argument("id"); b.add_argument("--question", default=None)
    b.add_argument("--datasets", nargs="*", default=None); b.add_argument("--note", default="")

    args = ap.parse_args(argv)
    if args.cmd == "status":
        from . import status
        try:
            data = (
                status.project_status(args.project, base=args.base, live_colab=args.live_colab)
                if args.project
                else status.overview(base=args.base, live_colab=args.live_colab)
            )
        except FileNotFoundError as exc:
            print(str(exc), file=sys.stderr)
            raise SystemExit(1) from exc
        if args.json:
            print(json.dumps(data, indent=2, ensure_ascii=False, default=str))
        else:
            print(status.format_project(data) if args.project else status.format_overview(data))
        return
    if args.cmd == "synthesize":
        from .synthesis import synthesize
        print(synthesize(args.project, args.orthologs))
        return
    if args.cmd == "doctor":
        from . import doctor
        rows = doctor.inspect(args.project)
        print(json.dumps({"checks": rows}, ensure_ascii=False, indent=2) if args.json else
              "\n".join(f"{x['status']:4}  {x['name']:16} {x['detail']}  {x['fix']}" for x in rows))
        if any(x["status"] == "FAIL" for x in rows):
            raise SystemExit(1)
        return
    if args.cmd == "cache":
        from . import shared
        print(json.dumps(shared.cache(args.project, args.action == "prune", args.keep_latest), indent=2))
        return
    if args.cmd == "library" or args.cmd == "lib":
        _library_cmd(args)
        return
    if args.cmd in ("fig", "figures"):
        _fig_cmd(args)
        return
    if args.cmd in ("cosci", "workbench"):
        _cosci_cmd(args)
        return
    if args.cmd == "trace":
        from . import provenance as pv
        node = pv.trace(args.project, args.file)
        print(json.dumps(node, indent=2, ensure_ascii=False, default=str) if args.json else pv.trace_text(node))
        return
    if args.cmd == "memory":
        from . import memory
        from .project import default_base
        base = args.base if getattr(args, "base", None) else default_base()
        db = getattr(args, "db", None)
        if args.mcmd == "index":
            info = memory.build_index(base=base, db_path=db, force=args.force)
            print(json.dumps(info, indent=2, ensure_ascii=False) if args.json
                  else f"indexed {info['n_chunks']} chunks, {info['n_card_history']} card runs -> {info['db_path']}")
        elif args.mcmd in ("ask", "search"):
            hits = memory.search(args.query, kind=args.kind, project=args.project, limit=args.limit,
                                 db_path=db, base=base, log_lesson_hits=not args.no_log)
            if args.json:
                print(json.dumps(hits, indent=2, ensure_ascii=False))
            else:
                for h in hits:
                    print(f"[{h['kind']}] {h['title']}  ({h['source_file']}:{h['source_line']})\n  {h['snippet']}")
                if not hits:
                    print("no matching memory entries")
        elif args.mcmd == "brief":
            print(memory.brief(args.query, limit=args.limit, project=args.project,
                               repo_only=args.repo_only, db_path=db, base=base))
        elif args.mcmd == "dream":
            from . import dream
            r = dream.dream(base=base, days=args.days, stale_days=args.stale_days, private_dirs=args.private,
                            propose=not args.no_propose)
            print(json.dumps(r, indent=2, ensure_ascii=False) if args.json else dream.report_md(r))
        elif args.mcmd == "card":
            prof = memory.card_profile(args.card_id, db_path=db, base=base)
            if args.json:
                print(json.dumps(prof, indent=2, ensure_ascii=False, default=str))
            else:
                c = prof["card"]
                print(f"{c['id']} ({c['status']}): {prof['n_uses']} run(s) across {prof['n_projects']} project(s), "
                      f"{prof['n_failures']} failure(s)")
                for h in prof["history"][:10]:
                    print(f"  {h['project']} · {h['dataset']} [{h['status']}] ({h['source_file']}:{h['source_line']}) {h['note']}")
        elif args.mcmd == "lessons":
            if args.propose_prune:
                props = memory.propose_prune_lessons(base=base, stale_days=args.days)
                print(json.dumps(props, indent=2, ensure_ascii=False) if args.json
                      else f"proposed {len(props)} stale lesson(s) for pruning in learn/inbox/")
            else:
                rows = memory.lesson_usage(base=base, stale_days=args.days)
                if args.stale:
                    rows = [r for r in rows if r["stale"]]
                if args.json:
                    print(json.dumps(rows, indent=2, ensure_ascii=False))
                else:
                    for r in rows:
                        mark = "STALE" if r["stale"] else "active"
                        print(f"{r['id']}  {mark:<6}  unused={r['unused_days']}d  hits={r['hits']}  refs={r['static_refs']}  "
                              f"LESSONS.md:{r['line']}  {r['text'][:70]}")
        elif args.mcmd == "cite-lesson":
            rec = memory.cite_lesson(args.lesson_id, project=args.project, note=args.note)
            print(json.dumps(rec, ensure_ascii=False))
        elif args.mcmd == "status":
            st = memory.status(db_path=db)
            print(json.dumps(st, indent=2, ensure_ascii=False) if args.json
                  else (f"{st['db_path']}: {st['n_chunks']} chunks (built {st['built_at']})" if st["exists"]
                        else f"{st['db_path']}: not built yet"))
        return
    if args.cmd == "repro":
        return _repro(args)
    if args.cmd == "adhoc":
        from . import adhoc
        if args.acmd == "init":
            p = adhoc.init(args.project, args.step, args.slot, args.modality, title=args.title,
                           dataset=args.dataset, plan_attach=not args.no_plan)
            print(p)
        elif args.acmd == "list":
            print(json.dumps(adhoc.list_steps(args.project), indent=2, ensure_ascii=False))
        elif args.acmd == "test":
            res = (adhoc.verify_benchmark(args.project, args.step) if args.bench
                   else adhoc.smoke_test(args.project, args.step, modality=args.modality))
            print(json.dumps(res, indent=2, ensure_ascii=False))
            if not res["ok"]:
                sys.exit(1)
        elif args.acmd == "promote":
            p = adhoc.promote(args.project, args.step, card_id=args.card_id, why=args.why,
                              citation=args.citation, doi=args.doi, pmid=args.pmid, repo=args.repo)
            print(p)
        return
    if args.cmd == "baidu":
        from . import baidu_sync as bs
        if args.bcmd == "check":
            st = bs.check_setup(args.remote)
            print(f"colab CLI:  {st['colab_bin'] or '缺失'}")
            print(f"baidu 配置: {st['baidu_cfg_path']} "
                  + (f"(已配置 {st['baidu_cfg']['bduss_preview'] or 'cookies'}, svip={st['baidu_cfg']['svip']})"
                     if st["baidu_cfg"]["has_auth"] else "(未配置)"))
            print(f"rclone:     {st['rclone_bin'] or '未在 PATH 找到（仅提示，实际在 Colab 运行）'}")
            print(f"rclone.conf:{st['rclone_conf'] or '未找到'} "
                  + (f"(remotes: {', '.join(st['remotes']) or '无'}; 目标 {st['remote']}: "
                     f"{'OK' if st['remote_ok'] else '缺失'})" if st["rclone_conf"] else ""))
            if st["ok"]:
                print("状态: 已就绪，可运行 `python -m bioflow baidu pull <网盘路径> --dry-run`。")
            else:
                print("待完成:")
                for m in st["missing"]:
                    print("  -", m)
                sys.exit(1)
        elif args.bcmd == "setup":
            bduss, stoken, cookies = args.bduss, args.stoken, args.cookies
            existing = bs.load_baidu_config()
            has_existing = bool(existing.get("cookies") or existing.get("bduss"))
            has_opts = args.svip is not None or args.remote is not None or args.dest_root is not None
            if not bduss and not cookies and not (has_existing and has_opts):
                import getpass
                bduss = getpass.getpass("请输入百度网盘 BDUSS (直接回车取消): ").strip()
                if not bduss:
                    print("已取消。", file=sys.stderr)
                    sys.exit(1)
                if stoken is None:
                    stoken = getpass.getpass("请输入百度网盘 STOKEN (可选，直接回车跳过): ").strip() or None
            p = bs.save_baidu_config(bduss=bduss, stoken=stoken, cookies=cookies,
                                     svip=args.svip, remote=args.remote, dest_root=args.dest_root)
            cfg = bs.load_baidu_config(p)
            print(f"已保存至 {p} ({bs.mask_secret(cfg.get('bduss') or cfg.get('cookies'))}, svip={cfg.get('svip', False)})")
        elif args.bcmd == "ls":
            try:
                sys.exit(bs.ls_baidu(args.path, session=args.session, keep=args.keep))
            except RuntimeError as e:
                print(e, file=sys.stderr)
                sys.exit(1)
        elif args.bcmd == "pull":
            try:
                rc = bs.pull_to_gdrive(
                    args.src, args.dst, remote=args.remote, session=args.session, svip=args.svip,
                    parallel=args.parallel, max_load=args.max_load, batch_gb=args.batch_gb,
                    include=args.include, exclude=args.exclude, dry_run=args.dry_run,
                    overwrite=args.overwrite, keep=args.keep, log=args.log,
                )
                sys.exit(rc)
            except RuntimeError as e:
                print(e, file=sys.stderr)
                sys.exit(1)
        return
    if args.cmd == "topic":
        from . import notebook as nb, shared
        from .project import new_topic, program_of
        if args.what == "new":
            t = new_topic(args.program, args.question, args.slug, args.datasets, args.source, args.result, args.note)
            print(f"{t}\nnext: edit {t / 'plan.yaml'} (hypothesis, steps), approve it, then: python -m bioflow run {t}")
        else:
            prog = program_of(args.program)
            for t in nb.program_topics(prog):
                s = nb.summarize(t)
                src = s["derived_from"] or {}
                print(f"{s['name']}\t{s['stats']['pct']}%\t{(s['plan'] or {}).get('status') or '-'}\t{s['topic']}"
                      + (f"\t<- {src.get('topic')} {src.get('result') or ''}".rstrip() if src else ""))
            for m in shared.index(prog):
                print(f"shared\t{m['dataset']}\t{m['stage']}_{m['sig']}\t{m['n_obs']} obs\t{m['size_mb']} MB"
                      f"\tmade by {m['producer']}\tused by {', '.join(m['used_by'] or [])}")
        return
    if args.cmd == "learn":
        from . import learn
        w = args.what or "inbox"
        if w == "watch":
            d = learn.watch(args.days, top=args.top, sources=tuple(args.source))
            print(learn.digest_md(d))
        elif w == "accept":
            print("written:", learn.accept(args.kind, args.id, note=args.note))
        elif w == "reject":
            print(learn.reject(args.kind, args.id, args.reason))
        elif w == "window":
            start, days = learn.window()
            print(f"search from {start} to today ({days} days)")
        elif w == "seen":
            for x, k in learn.check_seen(args.items):
                print(f"{'SEEN ' + k if k else 'NEW'}\t{x}")
        elif w == "ingest":
            from pathlib import Path
            found = json.loads(Path(args.file).read_text(encoding="utf-8"))
            d = learn.ingest(found, args.found_by, crosscheck=not args.no_crosscheck)
            print(learn.ingest_md(d))
        elif w == "propose-lesson":
            x = learn.propose_lesson(args.text, args.why, args.applies_to, args.source, args.found_by,
                                     lid=args.lid, origin=args.origin, supersedes=args.supersedes)
            print(f"queued lesson {x['id']}" + (" (replaces an existing lesson)" if x.get("action") == "supersede" else ""))
        elif w == "check":
            bad = learn.check()
            print(json.dumps(bad or {"ok": True}, indent=2, ensure_ascii=False))
            sys.exit(1 if bad else 0)
        else:
            ib = learn.inbox()
            for c in ib["cards"]:
                rv = c.get("review", {})
                print(f"card\t{c['id']}\t{c['slot']}\t{c['status']}\t{rv.get('kind')}\t{c['title']}"
                      + (f"\tPROBLEMS: {'; '.join(c['problems'])}" if c["problems"] else ""))
            for x in ib["lessons"]:
                print(f"lesson\t{x['id']}\t{x['text'][:90]}")
            if not ib["cards"] and not ib["lessons"]:
                print("inbox empty")
        return
    if args.cmd == "decisions":
        from . import decisions as dc
        if args.resolve:
            print(dc.resolve(args.project, args.resolve[0], args.resolve[1]))
        elif args.seen:
            dc.mark_seen(args.project)
        elif args.all:
            print(dc.report_section(args.project))
        else:
            print(dc.summary_text(args.project) or "nothing waiting")
        return
    if args.cmd == "paper":
        from pathlib import Path
        from . import paper
        from .project import default_base, resolve_topic
        proj = Path(args.project)
        proj = proj if proj.exists() else resolve_topic(default_base(), args.project)
        ids = lambda s: [x.strip() for x in s.split(",") if x.strip()]  # noqa: E731
        if args.pcmd == "draft":
            print(paper.draft(proj, args.title, args.force))
        elif args.pcmd == "comments":
            print(paper.comments_text(proj, args.all))
        elif args.pcmd == "path":
            print(paper.version_path(proj, args.v))
        elif args.pcmd == "save":
            replies = dict(r.split("=", 1) for r in args.reply)
            v = paper.save_version(proj, Path(args.file).read_text(encoding="utf-8"), by=args.by, note=args.note,
                                   done=ids(args.done), wontfix=ids(args.wontfix), replies=replies)
            left = paper.open_comments(proj)
            print(f"saved v{v['v']:03d}: {paper.version_path(proj)}")
            if left:
                print(f"{len(left)} comment(s) still open: " + ", ".join(c["id"] for c in left))
        elif args.pcmd == "reply":
            print(paper.set_comment(proj, args.id, status=args.status, reply=args.text, by="agent"))
        elif args.pcmd == "diff":
            print("\n".join(paper.diff(proj, args.a, args.b)))
        elif args.pcmd == "history":
            for v in paper.meta(proj)["versions"]:
                print(f"v{v['v']:03d} · {v['at'][:16]} · {v['by']} · {v.get('note', '')}"
                      + (f" · closed {', '.join(v['addressed'])}" if v.get("addressed") else ""))
        elif args.pcmd == "check":
            res = paper.check(proj)
            for k, v in res.items():
                print(f"{k}: {len(v)}")
                for x in v:
                    print("  -", x)
        elif args.pcmd == "export":
            print(paper.export(proj, args.to, style=args.style))
        elif args.pcmd == "bundle":
            from .bundle import build
            print(build(proj, args.style, args.zip))
        elif args.pcmd == "cite":
            v = paper.cite(proj, args.para, args.ids, args.after, by=args.by)
            print(f"saved v{v['v']:03d}: {v['note']}")
        return
    if args.cmd == "refs":
        import json as _json
        from pathlib import Path
        from . import paper, refs
        from .project import default_base, resolve_topic
        proj = Path(args.project)
        proj = proj if proj.exists() else resolve_topic(default_base(), args.project)

        def doc():
            f = proj / "report" / "report.md" if getattr(args, "report", False) else paper.version_path(proj)
            return f, f.read_text(encoding="utf-8")

        def show(es):
            for e in es:
                v = e.get("verification", {})
                print(f"@{e['key']:<28} {v.get('status', 'unchecked'):<10} {e.get('year', '')} "
                      f"{(e.get('authors') or [''])[0]} · {e.get('title', '')[:70]}"
                      + (f"  [{v['notes']}]" if v.get("notes") else ""))
        if args.rcmd == "list":
            show(refs.library(proj))
            print(refs.folder(proj) / refs.LIB)
        elif args.rcmd == "render":
            print(refs.render(doc()[1], refs.library(proj), args.style))
        elif args.rcmd == "add":
            show(refs.add(proj, args.ids, found_by=args.found_by))
        elif args.rcmd == "import":
            show(refs.import_file(proj, args.file) if args.file else
                 refs.import_cards(proj) if args.cards else refs.import_papers_json(proj))
        elif args.rcmd == "verify":
            show(refs.verify(proj, args.keys or None, args.unchecked))
        elif args.rcmd == "normalize":
            f, md = doc()
            new, missing = refs.normalize(md, refs.library(proj))
            if missing:
                refs.add(proj, missing, found_by="refs normalize")
                new, missing = refs.normalize(new, refs.library(proj))
            if new == md:
                print("nothing to change")
            elif args.report:
                f.write_text(new, encoding="utf-8")
                print(f"updated {f}")
            else:
                v = paper.save_version(proj, new, note="PMID/DOI mentions turned into [@key] citations")
                print(f"saved v{v['v']:03d}")
        elif args.rcmd == "check":
            print(refs.check_text(refs.check(proj, doc()[1])))
        elif args.rcmd == "support":
            rows = refs.pending_support(proj, doc()[1])
            if args.json:
                print(_json.dumps(rows, ensure_ascii=False, indent=1))
            for r in [] if args.json else rows:
                print(f"\n@{r['key']} ({r['status']}) · paragraph {r['para']} · overlap {r['overlap']:.2f}\n"
                      f"  sentence: {r['sentence']}\n  title: {r['title']}\n  abstract: {r['abstract'][:900] or '(none)'}")
            if not rows:
                print("every citing sentence has a judgement")
        elif args.rcmd == "judge":
            print(refs.judge(proj, args.key, args.sentence, args.verdict, args.note, args.by, md=doc()[1]))
        elif args.rcmd == "export":
            cited = doc()[1] if args.cited else None
            out = args.out or (paper.folder(proj) / f"references.{args.to}" if args.cited else None)
            print(refs.export(proj, args.to, cited, out))
        elif args.rcmd == "zotero":
            print(refs.zotero_push(proj, args.collection) if args.action == "push"
                  else f"pulled {len(refs.zotero_pull(proj, args.collection))} item(s)")
        return
    if args.cmd == "edits":
        import json as _json
        from . import edits as ed, notebook as nb
        from pathlib import Path
        from .project import default_base, resolve_topic
        base = default_base()
        if args.project:
            p = Path(args.project)
            targets = [p if p.exists() else resolve_topic(base, args.project)]
        else:
            targets = nb.list_projects(base)
        for t in targets:
            rows = ed._mine(t, ed.load(t)) if args.all else ed.unread(t, args.agent)
            if args.json:
                print(_json.dumps(rows, ensure_ascii=False, indent=1))
            elif rows:
                print(f"== {t.name}: {len(rows)} 条{'' if args.all else '新'}修改 ==")
                print(ed.text(rows))
            elif args.project:
                print("没有新的修改" if not args.all else "还没有修改记录")
            if not args.peek:
                ed.mark_read(t, args.agent)
        return
    if args.cmd == "gate":
        from . import gate
        res = gate.recheck(args.project, args.dataset)
        if args.json:
            print(json.dumps(res, indent=2, ensure_ascii=False))
        for g in [] if args.json else res:
            print(f"[{g['dataset']}] {g['status']}")
            for i in g["issues"]:
                print(f"  {i['level']:5s} {i['id']}: {i['zh']}" + (f" → {i['fix']}" if i.get("fix") else ""))
        if not res:
            print("nothing to check yet (no results/summary or results/gate for this project)")
        sys.exit(1 if any(g["status"] == "block" for g in res) else 0)
    if args.cmd == "method":
        from . import plan as pl
        print(pl.set_step_card(args.project, args.dataset, args.step, None if args.card == "none" else args.card))
        return
    if args.cmd in ("draft", "export"):
        from . import draft
        if args.cmd == "draft":
            out = draft.draft_report(args.project, args.title)
            print(out)
            print("open AGENT items:", len(draft.todo_markers(out)))
        else:
            print(draft.export(args.project, args.to, style=args.style))
        return
    if args.cmd == "profile":
        from pathlib import Path
        from . import geo, repos
        for gse in args.gse:
            prof = (
                repos.profile(gse, organism=args.organism)
                if gse.upper().startswith(("PXD", "ST", "E-MTAB-", "S-BSST", "TCGA-"))
                else geo.profile(gse, organism=args.organism)
            )
            print(geo.report(prof))
            if args.sheet:
                Path(args.sheet).mkdir(parents=True, exist_ok=True)
                for mod in prof.groups:
                    f = Path(args.sheet) / f"{gse}_{mod.replace('/', '_')}_samplesheet.csv"
                    geo.samplesheet(prof, mod, only_ready=False).to_csv(f, index=False)
                    print("wrote", f)
        return
    if args.cmd == "plan":
        from . import plan as pl
        if args.check:
            p = pl.load(args.project)
            print(pl.summary(p))
            bad = pl.check(p, args.project)
            print("OK" if not bad else "\n".join("- " + b for b in bad))
            sys.exit(1 if bad else 0)
        out = pl.draft(args.project, args.gse, organism=args.organism, topic=args.topic)
        print(out)
        print(pl.summary(pl.load(args.project)))
        bad = pl.check(pl.load(args.project))
        if bad:
            print("to fill before approval:\n" + "\n".join("- " + b for b in bad))
        return
    if args.cmd == "run":
        from . import plan as pl, recipes
        res = recipes.run_plan(args.project, pl.load(args.project), args.data, args.only,
                               args.quick, args.force, reflect=not args.no_reflect,
                               checkpoint=args.checkpoint, resume=args.resume)
        print(json.dumps({k: {kk: v.get(kk) for kk in ("n_cells", "n_spots", "de_order")}
                          for k, v in res.items()}, indent=2, default=str))
        if args.report:
            from . import decisions as dc, draft
            print(draft.draft_report(args.project))
            if dc.pending(args.project):
                print("report drafted with a 'waiting for decisions' banner; answer them and re-run")
        return
    if args.cmd == "reflect":
        from . import reflect as rf
        from .project import default_base
        if args.propose:
            base = args.base or default_base()
            items = rf.promote_recurring(base)
            if args.json:
                print(json.dumps(items, indent=2, ensure_ascii=False))
            else:
                print(f"proposed {len(items)} lesson(s)" if items else "no new recurring causes (>= 2 projects)")
                for x in items:
                    print(f"  - {x['id']}: {x['text']}")
            return
        if not args.project:
            sys.exit("project is required unless --propose is set")
        res = rf.review_project(args.project, dataset=args.dataset, run_id=args.run_id, reviewer=args.reviewer)
        if args.json:
            print(json.dumps(res, indent=2, ensure_ascii=False))
        else:
            print(f"reflect {res['project']} ({res['run_id']}): {len(res['entries'])} finding(s)")
            for e in res["entries"]:
                print(f"  [{e['category']}] {e['dataset']} · {e['cause_key']} ({e['outcome']}): {e['issue']}")
        return
    if args.cmd == "notebook":
        from . import notebook_server
        from .project import default_base
        if args.export:
            print(notebook_server.export_html(args.base or default_base(), args.export))
        else:
            notebook_server.serve(args.base, args.port, not args.no_open, host=args.host,
                                  tailscale=args.tailscale, token=args.token, readonly=args.readonly,
                                  no_token=args.no_token)
        return
    if args.cmd == "note":
        from . import notebook as nb
        if args.what == "init":
            nb.init_notebook(args.project)
        elif args.what == "step":
            print(nb.set_step(args.project, args.dataset, args.step, args.status, args.method, args.note))
        elif args.what == "todo":
            nb.add_todo(args.project, args.text, args.due, args.important)
        elif args.what == "dataset":
            fields = {k: getattr(args, k) for k in ["title", "modality", "organism", "design", "source",
                                                    "url", "role", "status", "notes", "samples"]}
            print(nb.upsert_dataset(args.project, args.id, **fields))
        elif args.what == "sync":
            from .project import default_base
            print("synced:", ", ".join(nb.sync_projects(args.src, args.dst or default_base())) or "nothing")
        elif args.what == "log":
            nb.log(args.project, args.message)
        return
    if args.cmd == "intake":
        print(run_intake(args.topic, args.query, modalities=tuple(args.modalities), base=args.base,
                         require_any=args.require))
    elif args.cmd == "pubmed":
        for p in search.search_pubmed(args.query, args.n, args.years, args.reviews):
            print(f"{p.pmid}\t{p.year}\t{p.journal}\t{p.title}")
    elif args.cmd == "geo":
        for g in search.search_geo(args.query, args.modality, args.organism, args.n):
            print(f"{g.accession}\t{g.modality}\t{g.organism}\t{g.n_samples}\t{g.title}")
    elif args.cmd == "methods":
        if args.check:
            problems = methods.check_all()
            print(json.dumps(problems or {"ok": len(methods.load_cards())}, indent=2))
            sys.exit(1 if problems else 0)
        for c in methods.search(args.modality, args.slot, args.keyword, args.status):
            star = "*" if c.get("default") else " "
            print(f"{c['slot']}\t{star} {c['id']}\t{c['status']}\t{c['title']}")
    elif args.cmd == "bench":
        from . import bench
        if args.list:
            for r in bench.coverage():
                if r["status"] != "verified" and not r["cases"]:
                    continue
                star = "*" if r["default"] else " "
                tiers = "+".join(r["tiers"]) or "-"
                score = f"{r['passed']}/{r['total']}" if r["total"] else "-"
                print(f"{star} {r['card']:<32}{r['status']:<9}{tiers:<15}{r['grade']:<9}{score:<6}{r['date']}")
            return
        tiers = tuple(t.strip() for t in args.tier.split(",") if t.strip())
        bad = [t for t in tiers if t not in bench.TIERS]
        if bad:
            sys.exit(f"unknown tier {bad}; use {', '.join(bench.TIERS)}")
        res = bench.run(args.cards or None, tiers=tiers, write=not args.dry)
        run_ = [r for r in res if not r.get("skipped")]
        failed = [r for r in run_ if not r["ok"]]
        print(f"{len(run_) - len(failed)}/{len(run_)} cases passed"
              + (f", {len(res) - len(run_)} skipped" if len(res) > len(run_) else "")
              + ("" if args.dry else "; scores in methods/<id>/scores.json"))
        sys.exit(1 if failed else 0)
    elif args.cmd == "report":
        if args.check:
            res = report.check_all(args.project)
            for kind, bad in res.items():
                print(f"[{kind}] " + ("OK" if not bad else f"{len(bad)} issue(s)"))
                for b in bad:
                    print("  " + b)
            sys.exit(1 if any(v for k, v in res.items() if k != "warnings") else 0)
        print(report.new_report(args.project, args.title or "Analysis report"))


def _fig_cmd(args) -> None:
    from pathlib import Path
    from . import figure_review as fr, figures
    from .project import default_base, resolve_topic

    proj = Path(args.project)
    proj = proj if proj.exists() else resolve_topic(default_base(), args.project)
    ids = lambda s: [x.strip() for x in s.split(",") if x.strip()]  # noqa: E731

    if args.fcmd == "list":
        rows = fr.list_figures(proj)
        if args.json:
            print(json.dumps(rows, indent=2, ensure_ascii=False))
            return
        if not rows:
            print("no figures in results/figures/")
            return
        for r in rows:
            chk = "ok" if r.get("check_ok") is True else (f"{r.get('n_issues')} issue(s)" if r.get("check_ok") is False else "-")
            req = "  [requested]" if r.get("request") else ""
            print(f"{r['stem']:<32} v{r['current']:03d} ({r['n_versions']} ver)  open={r['open']}  check={chk}{req}")
        return
    if args.fcmd == "comments":
        if args.json:
            if args.figure:
                rows = fr.comments(proj, args.figure) if args.all else fr.open_comments(proj, args.figure)
                print(json.dumps(rows, indent=2, ensure_ascii=False))
            else:
                out = []
                for f in fr.list_figures(proj):
                    rows = fr.comments(proj, f["stem"]) if args.all else fr.open_comments(proj, f["stem"])
                    if rows or args.all:
                        out.append({"figure": f["stem"], "comments": rows})
                print(json.dumps(out, indent=2, ensure_ascii=False))
            return
        print(fr.comments_text(proj, args.figure, all_=args.all))
        return
    if args.fcmd in ("save", "snapshot"):
        replies = dict(r.split("=", 1) for r in args.reply)
        ver = fr.snapshot(
            proj,
            args.figure,
            by=args.by,
            note=args.note,
            done=ids(args.done),
            wontfix=ids(args.wontfix),
            replies=replies,
            force=args.force,
            clear_request=True,
        )
        stem = fr.validate_figure(args.figure)
        left = fr.open_comments(proj, stem)
        print(f"saved v{ver['v']:03d}: {fr.safe_version_png(proj, stem, ver['v'])}")
        if left:
            print(f"{len(left)} comment(s) still open: " + ", ".join(c["id"] for c in left))
        return
    if args.fcmd == "reply":
        print(fr.set_comment(proj, args.figure, args.id, status=args.status, reply=args.text, by="agent"))
        return
    if args.fcmd == "history":
        m = fr.meta(proj, args.figure)
        vers = m.get("versions") or []
        if not vers:
            print("no archived figure versions yet")
            return
        for v in vers:
            chk = "check ok" if v.get("check_ok") is True else (
                f"{v.get('n_issues')} issue(s)" if v.get("check_ok") is False else "unchecked"
            )
            print(
                f"v{v['v']:03d} · {str(v.get('at', ''))[:16]} · {v.get('by', '')} · {chk}"
                + (f" · {v['note']}" if v.get("note") else "")
                + (f" · closed {', '.join(v['addressed'])}" if v.get("addressed") else "")
            )
        return
    if args.fcmd == "redraw":
        rep = figures.redraw_project(proj, style=args.style, dataset=args.dataset)
        print(json.dumps(rep, indent=2, ensure_ascii=False))
        return


def _library_cmd(args) -> None:
    import shutil
    from pathlib import Path
    from . import library

    base = args.base
    parse_tags = lambda s: [t.strip() for t in s.split(",") if t.strip()]
    if args.libcmd == "list":
        rows = library.list_resources(base=base, kind=args.kind, tag=args.tag)
        if args.json:
            print(json.dumps(rows, indent=2, ensure_ascii=False))
            return
        if not rows:
            print("no resources in _library/")
            return
        for r in rows:
            gs = r.get("genesets") or {}
            gs_info = f"{gs.get('n_sets', 0)} sets ({gs.get('n_unique_genes', 0)} genes)" if gs.get("n_sets") else "-"
            mb = (r.get("total_bytes") or 0) / (1024 * 1024)
            print(f"{r['id']:<30} {r.get('kind', ''):<12} {r.get('n_files', 0):>3d} files  {mb:6.1f} MB  {gs_info:<24} {r.get('title', '')}")
        return
    if args.libcmd == "add":
        tags = parse_tags(args.tags) if args.tags else None
        res = library.add_resource(
            args.path, base=base, rid=args.rid, title=args.title, kind=args.kind,
            organism=args.organism, tags=tags, description=args.desc,
            geneset_file=args.geneset_file, overwrite=args.overwrite,
        )
        print(json.dumps(res, indent=2, ensure_ascii=False))
        return
    if args.libcmd == "refresh":
        tags = parse_tags(args.tags) if args.tags is not None else None
        res = library.refresh_resource(
            args.id, base=base, title=args.title, kind=args.kind, organism=args.organism,
            tags=tags, description=args.desc, source=args.source, geneset_file=args.geneset_file,
        )
        print(json.dumps(res, indent=2, ensure_ascii=False))
        return
    if args.libcmd == "show":
        res = library.get_resource(args.id, base=base)
        if args.json:
            print(json.dumps(res, indent=2, ensure_ascii=False))
            return
        gs = res.get("genesets") or {}
        print(f"{res['id']} · {res.get('title')} [{res.get('kind')}] ({res.get('organism') or 'unspecified'})")
        if res.get("description"):
            print(f"  {res['description']}")
        print(f"  files: {res.get('n_files', 0)} ({(res.get('total_bytes') or 0) / (1024 * 1024):.2f} MB), "
              f"gene sets: {gs.get('n_sets', 0)} ({gs.get('n_unique_genes', 0)} unique genes)")
        for s in gs.get("sets") or []:
            print(f"    - {s['name']}: {s['n_genes']} genes ({', '.join(s.get('preview', [])[:5])}...)")
        return
    if args.libcmd == "sets":
        sets = library.load_genesets(args.id, base=base)
        if args.json:
            print(json.dumps(sets, indent=2, ensure_ascii=False))
            return
        for name, genes in sets.items():
            print(f"{name}\t{len(genes)}\t{', '.join(genes[:6])}")
        return
    if args.libcmd == "search":
        hits = library.search_genes(args.query, base=base, rid=args.rid)
        if args.json:
            print(json.dumps(hits, indent=2, ensure_ascii=False))
            return
        if not hits:
            print("no matches")
            return
        for h in hits:
            extra = ", ".join(h.get("matched_genes") or [])
            print(f"[{h['match_type']}] {h['resource_id']}" + (f"/{h['set_name']}" if h["set_name"] else "") + (f"  ({extra})" if extra else ""))
        return
    if args.libcmd == "update":
        tags = parse_tags(args.tags) if args.tags is not None else None
        readme = Path(args.readme_file).read_text(encoding="utf-8") if args.readme_file else None
        res = library.update_resource(
            args.id, base=base, title=args.title, kind=args.kind, organism=args.organism,
            tags=tags, description=args.desc, readme=readme,
        )
        print(json.dumps(res, indent=2, ensure_ascii=False))
        return
    if args.libcmd == "export":
        gmt = library.safe_gmt_file(args.id, base=base)
        if gmt is None:
            sys.exit(f"no genesets.gmt for {args.id!r}")
        if args.out:
            out = Path(args.out)
            out.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(gmt, out)
            print(out)
        else:
            print(gmt)
        return
    if args.libcmd == "remove":
        library.delete_resource(args.id, base=base)
        print(f"removed {args.id}")
        return


def _cosci_cmd(args) -> None:
    from pathlib import Path
    from . import co_scientist as cs

    if args.ccmd == "init":
        wb = cs.init_workbench(
            args.project, args.goal, effort=args.effort, compute_tier=args.tier,
            constraints=args.constraint, focus_areas=args.focus, avoid=args.avoid,
        )
        print(f"Co-Scientist Workbench ready: {cs.cosci_dir(args.project)}")
        print(f"  goal={wb['goal']} | effort={wb['effort']} | tier={wb['compute_tier']}")
        return
    if args.ccmd == "status":
        st = cs.state(args.project)
        if args.json:
            print(json.dumps(st, indent=2, ensure_ascii=False, default=str))
            return
        wb = st["workbench"]
        hyps = [h for h in st["hypotheses"] if h.get("status") != "archived"]
        print(f"Co-Scientist Workbench · {st['project']} | effort={wb['effort']} | tier={wb['compute_tier']} | round={wb['round']}")
        print(f"  Goal: {wb['goal']}")
        if wb.get("focus_areas"):
            print(f"  Focus: {', '.join(wb['focus_areas'])}")
        if wb.get("constraints"):
            print(f"  Constraints: {', '.join(wb['constraints'])}")
        if wb.get("avoid"):
            print(f"  Avoid: {', '.join(wb['avoid'])}")
        print(f"  Hypotheses ({len(hyps)}) · Reviews ({len(st['reviews'])}) · Debates ({len(st['debates'])}) · Clusters ({len((st['proximity'] or {}).get('clusters') or [])}):")
        for i, h in enumerate(hyps, 1):
            emp = (h.get("empirical") or {}).get("status", "untested")
            cl = f"C{h['cluster']}" if h.get("cluster") else "-"
            print(f"    {i}. [{h['id']}] Elo={h['elo']:.1f} ({h['wins']}-{h['losses']}-{h['draws']}) "
                  f"{cl} emp={emp} status={h['status']}  {h['title']}")
        return
    if args.ccmd == "steer":
        wb = cs.update_steering(
            args.project, goal=args.goal, effort=args.effort, compute_tier=args.tier,
            constraints=args.constraint, focus_areas=args.focus, avoid=args.avoid,
        )
        note = None
        if args.note:
            note = cs.add_steering_note(args.project, args.note, by=args.by, role=args.role)
        print(f"updated steering: effort={wb['effort']} tier={wb['compute_tier']}"
              + (f" + note {note['id']}" if note else ""))
        return
    if args.ccmd == "add":
        h = cs.add_hypothesis(
            args.project, args.title, args.statement, mechanism=args.mechanism,
            genes=args.genes, pathways=args.pathways, cell_types=args.cell_types,
            predictions=args.predict, evidence=args.evidence, citations=args.cite, by=args.by,
        )
        print(json.dumps(h, indent=2, ensure_ascii=False) if args.json
              else f"added {h['id']} (Elo {h['elo']:.1f}): {h['title']}")
        return
    if args.ccmd == "seed":
        created = cs.seed_from_results(args.project, max_hypotheses=args.n)
        if args.json:
            print(json.dumps(created, indent=2, ensure_ascii=False))
        else:
            print(f"seeded {len(created)} hypothesis(es): " + ", ".join(h["id"] for h in created))
        return
    if args.ccmd == "review":
        r = cs.add_review(
            args.project, args.id,
            novelty=args.novelty, plausibility=args.plausibility,
            testability=args.testability, grounding=args.grounding,
            verdict=args.verdict, strengths=args.strength, weaknesses=args.weakness,
            flaws=args.flaw, suggestions=args.suggestion, evidence=args.evidence,
            reviewer=args.reviewer,
        )
        print(f"recorded review {r['id']} for {r['hypothesis_id']}: overall={r['scores']['overall']}/5 ({r['verdict']})")
        return
    if args.ccmd == "proximity":
        prox = cs.compute_proximity(args.project, threshold=args.threshold)
        if args.json:
            print(json.dumps(prox, indent=2, ensure_ascii=False))
        else:
            print(f"{len(prox['clusters'])} cluster(s), {len(prox['near_duplicates'])} near-duplicate pair(s)")
            for c in prox["clusters"]:
                print(f"  C{c['id']} ({c['label']}): {', '.join(c['members'])}")
        return
    if args.ccmd == "match":
        ms = cs.suggest_matches(args.project, n=args.n)
        if args.json:
            print(json.dumps(ms, indent=2, ensure_ascii=False))
        else:
            for m in ms:
                print(f"  {m['a']} ({m['a_elo']:.1f}) vs {m['b']} ({m['b_elo']:.1f})  gap={m['elo_gap']}")
        return
    if args.ccmd == "debate":
        d = cs.record_debate(
            args.project, args.a, args.b, args.winner, args.rationale,
            key_differences=args.diff, decisive_evidence=args.evidence, judge=args.judge,
        )
        print(
            f"match {d['id']} (winner={d['winner']}): "
            f"{d['a']} {d['elo_before'][d['a']]:.1f}->{d['elo_after'][d['a']]:.1f} ({d['delta'][d['a']]:+.1f}), "
            f"{d['b']} {d['elo_before'][d['b']]:.1f}->{d['elo_after'][d['b']]:.1f} ({d['delta'][d['b']]:+.1f})"
        )
        return
    if args.ccmd == "evolve":
        h = cs.evolve_hypothesis(
            args.project, args.parents, args.title, args.statement,
            mode=args.mode, mechanism=args.mechanism,
            genes=args.genes, pathways=args.pathways, cell_types=args.cell_types,
            predictions=args.predict, evidence=args.evidence, citations=args.cite, by=args.by,
        )
        print(f"evolved {h['id']} ({h['evolution_mode']} from {','.join(h['parents'])}, Elo {h['elo']:.1f}): {h['title']}")
        return
    if args.ccmd == "verify":
        res = cs.verify_empirical(args.project, hid=args.hid, padj_cutoff=args.padj)
        if args.json:
            print(json.dumps([{"id": h["id"], "empirical": h["empirical"]} for h in res], indent=2, ensure_ascii=False))
        else:
            for h in res:
                e = h["empirical"]
                print(f"  {h['id']}: {e['status']} — {e['summary']}")
        return
    if args.ccmd == "auto-tournament":
        res = cs.run_empirical_tournament(args.project, n_matches=args.n)
        if args.json:
            print(json.dumps(res, indent=2, ensure_ascii=False))
        else:
            print(f"ran {len(res)} empirical tournament match(es)")
            for d in res:
                print(f"  {d['id']}: {d['a']} vs {d['b']} -> {d['winner']} ({d['rationale']})")
        return
    if args.ccmd == "meta-review":
        if args.file:
            p = cs.write_meta_review(args.project, Path(args.file).read_text(encoding="utf-8"))
            print(p)
        elif args.text:
            p = cs.write_meta_review(args.project, args.text)
            print(p)
        else:
            txt = cs.draft_meta_review(args.project)
            print(txt)
        return
    if args.ccmd == "brief":
        b = cs.agent_brief(args.project, args.role)
        if args.json:
            print(json.dumps(b, indent=2, ensure_ascii=False))
        else:
            print(f"[{b['role']}] {b['project']}\n{b['instruction']}\n")
            print(json.dumps({k: v for k, v in b.items() if k not in ("role", "project", "instruction")},
                             indent=2, ensure_ascii=False))
        return
    if args.ccmd == "promote":
        res = cs.promote_to_plan(args.project, args.id)
        print(f"promoted {res['hypothesis']} -> plan.yaml (+{len(res['added'])} predictions, total {res['total_plan_hypotheses']})")
        return
    if args.ccmd == "spawn":
        t = cs.spawn_subtopic(args.project, args.id, question=args.question, datasets=args.datasets, note=args.note)
        print(t)
        return


def _repro(args) -> None:
    from . import provenance as pv
    runs = pv.list_runs(args.project)
    if args.rcmd == "runs":
        if not runs:
            print("no runs recorded yet (bioflow run, or provenance.start_run in a script)")
        for r in runs:
            c, acc = r.get("code") or {}, r.get("accelerator") or {}
            print(f"{r['id']}  {r.get('status'):8} {r.get('kind'):6} seed={r.get('seed')}  "
                  f"bioflow {c.get('bioflow')} {str(c.get('commit') or '?')[:8]}{'*' if c.get('dirty') else ''}  "
                  f"py {r.get('python')}  {acc.get('gpu') or acc.get('tpu') or 'cpu'}  "
                  f"{r.get('n_outputs') or 0} outputs")
        return
    if not runs:
        sys.exit("no runs recorded yet")
    rid = getattr(args, "run", None) or runs[0]["id"]
    if args.rcmd == "show":
        r = pv.load_run(args.project, rid)
        print(json.dumps({k: r[k] for k in r if k not in ("outputs",)}, indent=2, ensure_ascii=False, default=str))
        print(f"{len(r['outputs'])} outputs (results/runs/{rid}/outputs.jsonl)")
    elif args.rcmd == "env":
        e = pv.env_check(args.project, rid)
        print(f"run {e['run']}: " + ("same environment" if not e["diff"] else "differences (recorded -> now):"))
        for k, v in e["diff"].items():
            if k == "packages":
                for p, (o, n) in v.items():
                    print(f"  {p}: {o} -> {n}")
            else:
                print(f"  {k}: {v[0]} -> {v[1]}")
        if e["diff"]:
            print(f"rebuild: pip install -r {e['requirements']}")
    elif args.rcmd == "compare":
        b = args.b or next((r["id"] for r in runs if r["id"] != args.a), None)
        if not b:
            sys.exit("need a second run")
        _print_compare(pv.compare(args.project, args.a, b))
    elif args.rcmd == "rerun":
        from . import recipes
        r = pv.load_run(args.project, rid)
        f = pv.Path(args.project) / pv.RUNS / rid / "plan.yaml"
        if not f.exists():
            sys.exit(f"run {rid} has no plan snapshot (only `bioflow run` runs can be rerun)")
        e = pv.env_check(args.project, rid)
        if e["diff"]:
            print("note: environment differs from the recorded run:", json.dumps(e["diff"], ensure_ascii=False))
        import yaml
        plan = yaml.safe_load(f.read_text(encoding="utf-8"))
        recipes.run_plan(args.project, plan, args.data or r.get("data_dir"), r.get("only"),
                         bool(r.get("quick")), bool(r.get("force")))
        new = pv.list_runs(args.project)[0]["id"]
        _print_compare(pv.compare(args.project, rid, new))


def _print_compare(c: dict) -> None:
    zh = {"identical": "完全相同", "same_numbers": "数值相同（文件字节不同）", "same_data": "图的数据相同",
          "differs": "不同", "only_a": f"只在 {c['a']}", "only_b": f"只在 {c['b']}"}
    print(f"{c['a']} vs {c['b']}: " + ("结果可复现" if c["reproduced"] else "结果有差异")
          + " · " + ", ".join(f"{zh.get(k, k)} {v}" for k, v in c["count"].items()))
    if c["seed"][0] != c["seed"][1]:
        print(f"  seed differs: {c['seed']}")
    if not c["plan_same"]:
        print("  plan differs")
    for k, v in c["env"].items():
        print(f"  env {k}: {v}")
    for f in c["files"]:
        if f["result"] not in ("identical", "same_numbers", "same_data"):
            print(f"  {zh.get(f['result'], f['result'])}: {f['path']}")


if __name__ == "__main__":
    main()
