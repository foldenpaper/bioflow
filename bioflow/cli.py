"""Command line: python -m bioflow <command> ..."""
from __future__ import annotations

import argparse
import json
import sys

from . import methods, report, search
from .project import run_intake


MEMORY_CMDS = ("index", "ask", "search", "brief", "dream", "card", "lessons", "cite-lesson", "status")
REPORT_CMDS = ("draft", "check", "conclude", "export", "new")
# old command -> new one; the old form still works for one version and says so on stderr
MOVED = {"draft": ["report", "draft"], "export": ["report", "export"], "conclude": ["report", "conclude"],
         "memory": ["learn"], "archive": ["fig", "archive"]}


def _legacy(argv: list[str]) -> list[str]:
    """Rewrite commands that moved in 0.50.0 (report draft, learn brief, fig archive ...)."""
    if not argv:
        return argv
    head, rest = argv[0], argv[1:]
    new = None
    if head in MOVED:
        new = MOVED[head] + rest
    elif head == "report" and rest and rest[0] not in REPORT_CMDS and rest[0] not in ("-h", "--help"):
        new = ["report", "check" if "--check" in rest else "new"] + [x for x in rest if x != "--check"]
    if new is None:
        return argv
    print(f"[bioflow] `bioflow {' '.join(argv[:2])}` is now `bioflow {' '.join(new[:3])}` "
          "(the old form goes away in the next version)", file=sys.stderr)
    return new


def main(argv=None):
    argv = _legacy(list(sys.argv[1:] if argv is None else argv))
    ap = argparse.ArgumentParser(prog="bioflow")
    sub = ap.add_subparsers(dest="cmd", required=True)

    a = sub.add_parser("status", help="fast 1-second read-only snapshot of all projects or one project")
    a.add_argument("project", nargs="?", default=None, help="project name, topic slug, or path (omit for workspace overview)")
    a.add_argument("--base", default=None)
    a.add_argument("--live-colab", action="store_true", help="query live `colab sessions` (adds ~5-8s network call)")
    a.add_argument("--json", action="store_true")

    a = sub.add_parser("synthesize", help="meta-analysis across matched independent cohorts")
    a.add_argument("project")
    a.add_argument("--orthologs", help="'auto' (built-in/library 1:1 mouse->human) or path to mouse,human CSV")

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
    a.add_argument("--index", action="store_true", help="rewrite methods/INDEX.md (one line per card)")
    a.add_argument("--preview", metavar="CARD", help="draw methods/<id>/preview.png from the card's toy case ('all')")
    a.add_argument("--gallery", action="store_true", help="rewrite methods/GALLERY.zh.md (Chinese, for people)")
    a.add_argument("--tuning", metavar="CARD", help="a card's tunable parameters and the value every project used")
    a.add_argument("--base", help="projects folder for --tuning (default: $BIOFLOW_PROJECTS / Drive)")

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

    a = sub.add_parser("verify-official", help="check cards call their official package the official way "
                       "(static calls, usage paradigm, vignette reference)")
    a.add_argument("cards", nargs="*", help="card ids (default: every card with methods/<id>/verify.yaml)")
    a.add_argument("--gate", default="static,paradigm", help="comma list of static, paradigm, reference "
                   "(reference downloads the vignette data and needs R)")
    a.add_argument("--only", help="run only this reference case id")
    a.add_argument("--strict", action="store_true", help="a skipped check (missing R package) counts as a failure")
    a.add_argument("--verbose", "-v", action="store_true", help="also list the checks that passed")
    a.add_argument("--json", action="store_true")
    a.add_argument("--coverage", action="store_true", help="which cards declare their official calls")
    a.add_argument("--install-hook", action="store_true", help="git pre-commit hook running the static gate")
    a = sub.add_parser("bench", help="score method cards on data with a known answer (methods/<id>/scores.json)")
    a.add_argument("cards", nargs="*", help="card ids (default: every card with a benchmark)")
    a.add_argument("--tier", default="toy,trap", help="comma list of toy, trap, public (public downloads data: Colab)")
    a.add_argument("--list", action="store_true", help="show each card's benchmark coverage and latest grade")
    a.add_argument("--dry", action="store_true", help="run but do not write scores.json")
    a.add_argument("--arena", action="store_true",
                   help="compare each named card with its challenger in learn/inbox/<id>/ (writes arena.json)")

    a = sub.add_parser("report", help="the report: draft | check | conclude | export | new")
    rpsub = a.add_subparsers(dest="rpcmd", required=True)
    b = rpsub.add_parser("draft", help="draft report.md from a finished run (fills data, methods, results)")
    b.add_argument("project"); b.add_argument("--title")
    b = rpsub.add_parser("check", help="numbers, up/down directions and units in report.md against the tables")
    b.add_argument("project")
    b = rpsub.add_parser("conclude", help="结论卡: score each claim in conclusions.yaml against the DE tables")
    b.add_argument("project")
    b.add_argument("--add", metavar="CLAIM", help="append a claim (with --genes and --direction)")
    b.add_argument("--genes", nargs="+", default=[]); b.add_argument("--direction", choices=["up", "down"])
    b.add_argument("--tables", nargs="+", default=None, help="only tables whose dataset or contrast contains these")
    b.add_argument("--alpha", type=float, default=0.05); b.add_argument("--json", action="store_true")
    b = rpsub.add_parser("export", help="report.md -> docx/pdf/html (pandoc)")
    b.add_argument("project")
    b.add_argument("--style", choices=["vancouver", "nature", "cell", "apa"], default="vancouver")
    b.add_argument("--to", default="docx", choices=["docx", "pdf", "html"])
    b = rpsub.add_parser("new", help="empty report.md from the template (no run needed)")
    b.add_argument("project"); b.add_argument("--title")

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
    a.add_argument("--probe", action="store_true", help="run Phase-0 fatal-flaw plan probe without full compute")

    a = sub.add_parser("reflect", help="independent post-run reflection, quality review, and recurring-lesson proposals")
    a.add_argument("project", nargs="?", help="project folder (omit when using --propose across --base)")
    a.add_argument("--dataset", default=None)
    a.add_argument("--run", dest="run_id", default=None)
    a.add_argument("--propose", action="store_true", help="propose recurring causes (>=2 projects) to learn/inbox/")
    a.add_argument("--base", default=None, help="projects base folder for --propose")
    a.add_argument("--reviewer", default="bioflow.reflect")
    a.add_argument("--audit", action="store_true", help="print dialectical pro/con audit and 8 hidden-variable diagnostics")
    a.add_argument("--json", action="store_true")

    a = sub.add_parser("decisions", help="list, answer or acknowledge a project's decisions")
    a.add_argument("project")
    a.add_argument("--resolve", nargs=2, metavar=("KEY", "OPTION"), help="answer a decision")
    a.add_argument("--seen", action="store_true", help="mark notices as told to the user")
    a.add_argument("--all", action="store_true", help="print the whole log")

    a = sub.add_parser("gate", help="result checks (replicates, batch, multiple testing, pseudoreplication); re-check from files")
    a.add_argument("project")
    a.add_argument("--dataset", default=None)
    a.add_argument("--json", action="store_true")

    a = sub.add_parser("review", help="one review: gate, figures, report, citations, paper, reflection, decisions, "
                                      "plus reconciliation of an agent answer against the record")
    a.add_argument("project")
    a.add_argument("--claims", default=None, help="file with the agent's answer to reconcile ('-' = stdin)")
    a.add_argument("--since", default=None, help="only work since this time (epoch seconds or ISO): new figures, runs")
    a.add_argument("--commands", default=None, help="file with the commands the agent ran, one per line")
    a.add_argument("--recheck", action="store_true", help="re-run the result gate from files first")
    a.add_argument("--no-save", action="store_true", help="do not write results/review/latest.json")
    a.add_argument("--json", action="store_true")
    a.add_argument("--limit", type=int, default=None, help="print at most this many items")
    a.add_argument("--only", default=None, help="comma list of sections: claims,gate,conclusions,figures,report,citations,paper,"
                                                "reflect,decisions (default all)")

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
    b = psub.add_parser("taste", help="journal criteria, hype stripping, and Bayesian taste audit")
    b.add_argument("project")
    b.add_argument("--prior", type=float, default=None,
                   help="base acceptance rate; used only with --lr-table")
    b.add_argument("--lr-table", default=None,
                   help="JSON of fitted likelihood ratios (taste.fit_lr_table); without it the score is uncalibrated")
    b.add_argument("--score", action="append", default=[], metavar="DIM=1..5",
                   help="dimension score (e.g. problem_significance=4), repeatable")
    b.add_argument("--save", action="store_true", help="write results/review/taste_audit.{json,md}")
    b.add_argument("--json", action="store_true")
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
    b = fsub.add_parser("style", help="list colour presets, or pick one for a project (redraw to apply)")
    b.add_argument("project", nargs="?"); b.add_argument("name", nargs="?")
    b = fsub.add_parser("redraw", help="redraw project figures from plot_data using style.json")
    b.add_argument("project"); b.add_argument("--dataset", default=None); b.add_argument("--style", default=None)
    a = fsub.add_parser("archive", help="move superseded figures/tables out of the main view and back (list, put, restore)")
    arsub = a.add_subparsers(dest="arcmd", required=True)
    b = arsub.add_parser("list", help="list archived bundles and items in results/_archive/")
    b.add_argument("project"); b.add_argument("--json", action="store_true")
    b = arsub.add_parser("put", help="move figures, tables, or plot_data into results/_archive/<bundle>/")
    b.add_argument("project")
    b.add_argument("--bundle", default=None, help="archive bundle id (default: archived_YYYYMMDD)")
    b.add_argument("--title", default="", help="short title for the archive bundle")
    b.add_argument("--note", default="", help="reason for archiving")
    b.add_argument("--fig", action="append", default=[], help="figure stem or filename in results/figures/ (repeatable)")
    b.add_argument("--table", action="append", default=[], help="table path or glob under results/tables/ (repeatable)")
    b.add_argument("--plot-data", dest="plot_data", action="append", default=[], help="plot_data path or glob under results/figures/plot_data/ (repeatable)")
    b.add_argument("--by", default="agent")
    b.add_argument("--json", action="store_true")
    b = arsub.add_parser("restore", help="restore an archived item or entire bundle back to main results/")
    b.add_argument("project"); b.add_argument("bundle")
    b.add_argument("--item", default=None, help="single item id (e.g. a001); omit to restore whole bundle")
    b.add_argument("--overwrite", action="store_true", help="overwrite live files if they already exist")
    b.add_argument("--json", action="store_true")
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

    a = sub.add_parser("learn", help="how BioFlow improves: literature watch, weekly review (dream), memory recall "
                                     "(brief), card arena (challenge), flaws become checks; all wait in the inbox")
    lsub = a.add_subparsers(dest="what")
    b = lsub.add_parser("watch", help="screen PubMed + bioRxiv -> learn/digests/<date>.md")
    b.add_argument("--days", type=int); b.add_argument("--top", type=int, default=25)
    b.add_argument("--source", nargs="*", default=["pubmed", "biorxiv"], choices=["pubmed", "biorxiv"])
    lsub.add_parser("inbox", help="list proposals waiting for review (default)")
    b = lsub.add_parser("accept", help="accept: learn accept card|lesson|check <id>")
    b.add_argument("kind", choices=["card", "lesson", "check"]); b.add_argument("id"); b.add_argument("--note", default="")
    b = lsub.add_parser("reject", help="reject: learn reject card|lesson|check <id> --reason ...")
    b.add_argument("kind", choices=["card", "lesson", "check"]); b.add_argument("id"); b.add_argument("--reason", default="")
    b = lsub.add_parser("challenge", help="start an improved version of a card in learn/inbox/<id>/ (then edit, bench --arena)")
    b.add_argument("card"); b.add_argument("--why", required=True, help="the failing case or finding it fixes")
    b.add_argument("--by", default="agent")
    b = lsub.add_parser("propose-check", help="queue a new benchmark case found from a flaw (check.yaml + case.py)")
    b.add_argument("spec", help="check.yaml: case, tier, why, origin, source, applies_to {card: {pass, params}}")
    b.add_argument("code", help="case.py registering @case(<name>) (imports from bioflow.bench_cases)")
    b.add_argument("--no-preview", action="store_true"); b.add_argument("--by", default="agent")
    b = lsub.add_parser("propose-lesson", help="queue a lesson for review in learn/inbox (never edits LESSONS.md)")
    b.add_argument("text"); b.add_argument("--why", required=True); b.add_argument("--applies-to", required=True)
    b.add_argument("--source", required=True, help="run id, file:line, DOI or PMID the lesson rests on")
    b.add_argument("--found-by", required=True); b.add_argument("--id", dest="lid", default=None)
    b.add_argument("--origin", default="agent"); b.add_argument("--supersedes", default=None,
                   help="lesson id (bioflow learn lessons) or exact LESSONS.md line this one replaces")
    lsub.add_parser("check", help="validate the inbox")
    lsub.add_parser("window", help="date window the next search must cover (since last run, 3-day overlap)")
    b = lsub.add_parser("seen", help="which DOIs / PMIDs / titles were already screened")
    b.add_argument("items", nargs="+")
    b = lsub.add_parser("ingest", help="record an agent's search results (JSON list), dedupe, cross-check for misses")
    b.add_argument("file"); b.add_argument("--found-by", required=True, help="e.g. 'Antigravity (Gemini + Google Search)'")
    b.add_argument("--no-crosscheck", action="store_true")
    # memory index, recall and weekly review (bioflow.memory, bioflow.dream), formerly `bioflow memory`
    msub = lsub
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

    a = sub.add_parser("trace", help="same as `origin --chain` (kept for old scripts): the derivation chain only")
    a.add_argument("project"); a.add_argument("file", help="path inside the project, e.g. results/figures/Figure_X.png")
    a.add_argument("--json", action="store_true")

    a = sub.add_parser("origin", help="出处 of a figure or table: run, code (kept script), steps, inputs, environment, review")
    a.add_argument("project"); a.add_argument("file", help="path inside the project, or absolute")
    a.add_argument("--json", action="store_true")
    a.add_argument("--chain", action="store_true",
                   help="only the derivation chain: figure -> plot data -> step, card, parameters -> inputs -> run")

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

    a = sub.add_parser("zh", help="Chinese display sidecars for notebook (cards, lessons)")
    zhsub = a.add_subparsers(dest="zcmd", required=True)
    b = zhsub.add_parser("status", help="list missing or stale card.zh.yaml and LESSONS.zh.yaml entries")
    b.add_argument("--json", action="store_true")
    b = zhsub.add_parser("stub", help="generate or update card.zh.yaml template(s)")
    b.add_argument("card_id", nargs="?", default=None, help="method card id (omit when using --all)")
    b.add_argument("--all", action="store_true", help="generate/update templates for all cards")
    zhsub.add_parser("lessons-stub", help="append untranslated LESSONS.md bullets into LESSONS.zh.yaml")

    a = sub.add_parser("install-agent", help="install BioFlow into Antigravity (desktop App, IDE, agy CLI) as a plugin")
    a.add_argument("--uninstall", action="store_true", help="remove the plugin")
    a.add_argument("--check", action="store_true", help="read-only: what agy has loaded (plugin, MCP, skills, models)")
    sub.add_parser("mcp", help="run BioFlow's MCP server on stdio (for any agent harness that speaks MCP)")

    args = ap.parse_args(argv)
    if args.cmd == "verify-official":
        from . import verify_official
        sys.exit(verify_official.main(args))
    if args.cmd == "install-agent":
        from . import agent_install
        if args.check:
            sys.exit(agent_install.check())
        agent_install.uninstall() if args.uninstall else agent_install.install()
        return
    if args.cmd == "mcp":
        from . import agent_install
        agent_install.serve_mcp()
        return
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
    if args.cmd == "zh":
        _zh_cmd(args)
        return
    if args.cmd in ("fig", "figures") and args.fcmd == "archive":
        return _archive_cmd(args)
    if args.cmd in ("fig", "figures"):
        _fig_cmd(args)
        return
    if args.cmd == "trace":
        from . import provenance as pv
        node = pv.trace(args.project, args.file)
        print(json.dumps(node, indent=2, ensure_ascii=False, default=str) if args.json else pv.trace_text(node))
        return
    if args.cmd == "report" and args.rpcmd == "conclude":
        from pathlib import Path
        from . import conclusions as cc
        from .project import default_base, resolve_topic
        proj = Path(args.project)
        proj = proj if proj.exists() else resolve_topic(default_base(), args.project)
        if args.add:
            if not args.direction:
                raise SystemExit("--add needs --direction up|down and --genes")
            print("added", cc.add(proj, args.add, args.genes, args.direction, args.tables)["id"])
        res = cc.check(proj, args.alpha)
        print(json.dumps(res, indent=2, ensure_ascii=False, default=str) if args.json else cc.text(res))
        return
    if args.cmd == "origin" and args.chain:
        from . import provenance as pv
        node = pv.trace(args.project, args.file)
        print(json.dumps(node, indent=2, ensure_ascii=False, default=str) if args.json else pv.trace_text(node))
        return
    if args.cmd == "origin":
        from pathlib import Path
        from . import origin as og
        from .project import default_base, resolve_topic
        proj = Path(args.project)
        proj = proj if proj.exists() else resolve_topic(default_base(), args.project)
        o = og.origin(proj, args.file)
        print(json.dumps(o, indent=2, ensure_ascii=False, default=str) if args.json else og.text(o))
        return
    if args.cmd == "learn" and args.what in MEMORY_CMDS:
        args.mcmd = args.what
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
        elif w == "challenge":
            from . import arena
            d = arena.challenge(args.card, args.why, by=args.by)
            print(f"challenger in {d}: edit its run.py (benchmark cases may be added, never dropped or loosened), "
                  f"then run: python -m bioflow bench --arena {args.card}")
        elif w == "propose-check":
            from pathlib import Path
            import yaml
            from . import checks
            spec = yaml.safe_load(Path(args.spec).read_text(encoding="utf-8"))
            d = checks.propose(spec, Path(args.code).read_text(encoding="utf-8"), by=args.by,
                               run_preview=not args.no_preview)
            print(checks.summary_md(yaml.safe_load((d / "check.yaml").read_text(encoding="utf-8"))))
            print(f"queued in {d}; the user reviews it in the notebook (知识库 → 待审核)")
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
            for x in ib["checks"]:
                print(f"check\t{x['case']}\t{x['tier']}\t{', '.join(x.get('applies_to') or {})}"
                      + (f"\tcatches {', '.join(x['caught'])}" if x["caught"] else ""))
            if not ib["cards"] and not ib["lessons"] and not ib["checks"]:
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
        elif args.pcmd == "taste":
            from . import taste
            parsed_scores: dict[str, int] = {}
            for item in args.score or []:
                if "=" not in item:
                    raise SystemExit(f"bad --score {item!r}; expected DIM=1..5")
                k, v = item.split("=", 1)
                parsed_scores[k.strip()] = int(v.strip())
            lr_table = None
            if args.lr_table:
                from pathlib import Path as _P
                raw_tab = json.loads(_P(args.lr_table).read_text(encoding="utf-8"))
                lr_table = {d: {int(k): float(v) for k, v in m.items()} for d, m in raw_tab.items()}
            elif args.prior is not None:
                raise SystemExit("--prior needs --lr-table: without fitted LRs no probability is reported")
            res = taste.blind_abstract_audit(proj, scores=parsed_scores or None, prior=args.prior,
                                             lr_table=lr_table, save=args.save)
            print(json.dumps(res, indent=2, ensure_ascii=False) if args.json else taste.format_text(res))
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
    if args.cmd == "review":
        from pathlib import Path
        from . import review as rv
        from .project import default_base, resolve_topic
        proj = Path(args.project)
        proj = proj if proj.exists() else resolve_topic(default_base(), args.project)
        claims = None
        if args.claims == "-":
            claims = sys.stdin.read()
        elif args.claims:
            claims = Path(args.claims).read_text(encoding="utf-8")
        cmds = Path(args.commands).read_text(encoding="utf-8").splitlines() if args.commands else None
        res = rv.review(proj, claims=claims, since=args.since, commands=cmds, recheck_gate=args.recheck,
                        save=not args.no_save, only=args.only.split(",") if args.only else None)
        print(json.dumps(res, indent=2, ensure_ascii=False) if args.json else rv.format_text(res, args.limit))
        sys.exit(1 if res["verdict"] == "block" else 0)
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
    if args.cmd == "report" and args.rpcmd in ("draft", "export"):
        from . import draft
        if args.rpcmd == "draft":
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
            adv = pl.advisories(p)
            if adv:
                print("advisories:\n" + "\n".join("- " + a for a in adv))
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
        if args.probe:
            from . import probe
            res = probe.probe_plan(pl.load(args.project), args.project)
            print(probe.format_text(res))
            sys.exit(1 if res["status"] == "block" else 0)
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
            audits = res.get("dialectical_audits") or {}
            if args.audit:
                for audit in audits.values():
                    print("\n" + rf.format_dialectical_md(audit))
            elif audits:
                for ds_id, audit in audits.items():
                    flagged = ", ".join(audit.get("flagged_hidden_variables") or []) or "none"
                    print(f"  [dialectical audit] {ds_id}: flagged hidden variables = {flagged} (run with --audit for details)")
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
        if args.index:
            out = methods.CARDS / "INDEX.md"
            out.write_text(methods.index_markdown(), encoding="utf-8")
            print(f"wrote {out}")
            return
        if args.tuning:
            from pathlib import Path as _Path

            from . import knowledge, project as P
            base = _Path(args.base) if args.base else P.default_base()
            for t in knowledge.tuning(base, args.tuning):
                changed = [u for u in t["used"] if u["changed"]]
                print(f"{t['param']} (default {t['default']!r}; {len(t['used'])} runs, {len(changed)} changed): {t['why']}")
                for u in changed:
                    print(f"    {u['project']}/{u['dataset']}: {u['value']!r}")
            return
        if args.preview or args.gallery:
            from . import preview
            ids = ([c["id"] for c in methods.load_cards() if preview.spec(c)] if args.preview == "all"
                   else [args.preview] if args.preview else [])
            for cid in ids:
                try:
                    print(f"wrote {preview.render(cid)}")
                except Exception as e:  # one broken preview must not stop the rest
                    print(f"{cid}: preview failed: {type(e).__name__}: {e}", file=sys.stderr)
            if args.gallery:
                out = methods.CARDS / "GALLERY.zh.md"
                out.write_text(preview.gallery_markdown(), encoding="utf-8")
                print(f"wrote {out}")
            return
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
        if args.arena:
            from . import arena
            if not args.cards:
                sys.exit("name the card(s): bench --arena <card>")
            verdicts = []
            for cid in args.cards:
                res = arena.compare(cid, tiers=tiers, write=not args.dry)
                print(arena.summary_md(res))
                verdicts.append(res["verdict"])
            sys.exit(0 if all(v == "win" for v in verdicts) else 1)
        res = bench.run(args.cards or None, tiers=tiers, write=not args.dry)
        run_ = [r for r in res if not r.get("skipped")]
        failed = [r for r in run_ if not r["ok"]]
        print(f"{len(run_) - len(failed)}/{len(run_)} cases passed"
              + (f", {len(res) - len(run_)} skipped" if len(res) > len(run_) else "")
              + ("" if args.dry else "; scores in methods/<id>/scores.json"))
        sys.exit(1 if failed else 0)
    elif args.cmd == "report":
        if args.rpcmd == "check":
            res = report.check_all(args.project)
            for kind, bad in res.items():
                print(f"[{kind}] " + ("OK" if not bad else f"{len(bad)} issue(s)"))
                for b in bad:
                    print("  " + b)
            sys.exit(1 if any(v for k, v in res.items() if k != "warnings") else 0)
        print(report.new_report(args.project, args.title or "Analysis report"))


def _zh_cmd(args) -> None:
    from . import i18n
    if args.zcmd == "status":
        st = i18n.status()
        if args.json:
            print(json.dumps(st, indent=2, ensure_ascii=False))
            return
        cards = st["cards"]
        missing = [c["id"] for c in cards if c["state"] == "missing"]
        stale = [c["id"] for c in cards if c["state"] == "stale"]
        todos = [c for c in cards if c["todos"] > 0]
        ok_n = sum(1 for c in cards if c["state"] == "ok" and c["todos"] == 0)
        print(f"cards: {ok_n}/{len(cards)} ok · {len(missing)} missing · {len(stale)} stale · {len(todos)} with TODO")
        for c in cards:
            if c["state"] != "ok" or c["todos"]:
                extra = f" ({c['todos']} TODO)" if c["todos"] else ""
                print(f"  {c['state']:<8} {c['id']}{extra}")
        ls = st["lessons"]
        print(f"lessons: {ls['ok']}/{ls['total']} ok · {ls['missing']} missing · {ls['stale']} stale")
        return
    if args.zcmd == "stub":
        if not args.all and not args.card_id:
            sys.exit("specify a card id or pass --all")
        ids = [c["id"] for c in methods.load_cards()] if args.all else [args.card_id]
        for cid in ids:
            print(f"wrote {i18n.stub(cid)}")
        return
    if args.zcmd == "lessons-stub":
        fp, added = i18n.lessons_stub()
        print(f"wrote {fp} ({added} new stub(s))")
        return


def _fig_cmd(args) -> None:
    from pathlib import Path
    from . import figure_review as fr, figures
    from .project import default_base, resolve_topic

    if args.fcmd == "style" and not args.project:
        for name, path in figures.available_styles().items():
            print(f"{name:16s} {figures._read_style(path, path.stat().st_mtime_ns).get('note', '')}")
        return
    proj = Path(args.project)
    proj = proj if proj.exists() else resolve_topic(default_base(), args.project)
    ids = lambda s: [x.strip() for x in s.split(",") if x.strip()]  # noqa: E731

    if args.fcmd == "style":
        if args.name:
            print(f"{proj.name}: colour preset -> {figures.set_project_style(proj, args.name)}; "
                  "run `bioflow fig redraw` to redraw existing figures")
        else:
            print(figures.project_style(proj) or "default")
        return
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


def _archive_cmd(args) -> None:
    from pathlib import Path
    from . import archive as ar, edits
    from .project import default_base, resolve_topic

    proj = Path(args.project)
    proj = proj if proj.exists() else resolve_topic(default_base(), args.project)

    if args.arcmd == "list":
        data = ar.list_archives(proj)
        if args.json:
            print(json.dumps(data, indent=2, ensure_ascii=False))
            return
        if not data["bundles"]:
            print("no archived results in results/_archive/")
            return
        print(
            f"Archive: {data['n_bundles']} bundle(s) · {data['n_items']} item(s) "
            f"(figures={data['n_figures']}, tables={data['n_tables']}, plot_data={data['n_plot_data']})"
        )
        for b in data["bundles"]:
            meta_s = f" — {b['title']}" if b.get("title") else ""
            note_s = f" ({b['note']})" if b.get("note") else ""
            print(f"\n[{b['id']}]{meta_s}{note_s}")
            for it in b["items"]:
                print(f"  {it['id']}  {it['kind']:<9}  {it['name']}  ({it['n_entries']} file/dir)")
        return

    if args.arcmd == "put":
        figs = list(args.fig or [])
        tbls = ar.expand_patterns(proj, args.table or [], base_prefix="results/tables/") if args.table else []
        pds = ar.expand_patterns(proj, args.plot_data or [], base_prefix="results/figures/plot_data/") if args.plot_data else []
        if not figs and not tbls and not pds:
            sys.exit("specify at least one --fig, --table, or --plot-data to archive")
        added = []
        bundle_used = args.bundle
        for f in figs:
            res = ar.archive_figure(proj, f, bundle=bundle_used, title=args.title, note=args.note, by=args.by)
            bundle_used = res["bundle"]
            added.append(res["item"])
        for t in tbls:
            res = ar.archive_table(proj, t, bundle=bundle_used, title=args.title, note=args.note, by=args.by)
            bundle_used = res["bundle"]
            added.append(res["item"])
        for pd_rel in pds:
            res = ar.archive_plot_data(proj, pd_rel, bundle=bundle_used, title=args.title, note=args.note, by=args.by)
            bundle_used = res["bundle"]
            added.append(res["item"])
        edits.record(
            proj, "归档", "", f"归档 {len(added)} 项至 results/_archive/{bundle_used}",
            "归档", f"results/_archive/{bundle_used}", by=args.by, note=args.note,
        )
        out = {"bundle": bundle_used, "n_archived": len(added), "items": added}
        if args.json:
            print(json.dumps(out, indent=2, ensure_ascii=False))
        else:
            print(f"archived {len(added)} item(s) -> results/_archive/{bundle_used}/")
            for it in added:
                print(f"  {it['id']}  {it['kind']:<9}  {it['name']}  ({len(it['entries'])} entry/entries)")
        return

    if args.arcmd == "restore":
        res = ar.restore(proj, args.bundle, item_id=args.item, overwrite=bool(args.overwrite))
        edits.record(
            proj, "归档", f"results/_archive/{args.bundle}",
            f"还原 {res['n_items']} 项（{', '.join(res['restored_names'][:3])}{'…' if len(res['restored_names']) > 3 else ''}）",
            "还原", f"results/_archive/{args.bundle}", by="agent",
        )
        if args.json:
            print(json.dumps(res, indent=2, ensure_ascii=False))
        else:
            print(f"restored {res['n_items']} item(s) ({res['n_entries']} entry/entries) from {args.bundle}")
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
