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

    a = sub.add_parser("intake", help="literature + dataset discovery -> plan.md")
    a.add_argument("topic")
    a.add_argument("--query", required=True, help="PubMed/GEO query, English")
    a.add_argument("--require", nargs="*", help="dataset must mention one of these terms, e.g. liver hepat")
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

    a = sub.add_parser("report", help="create report.md or check its numbers")
    a.add_argument("project")
    a.add_argument("--title")
    a.add_argument("--check", action="store_true")

    a = sub.add_parser("notebook", help="open the project notebook web view (localhost)")
    a.add_argument("--base", default=None, help="projects folder (default: $BIOFLOW_PROJECTS, Drive, ~/bioflow_projects)")
    a.add_argument("--port", type=int, default=8765)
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

    args = ap.parse_args(argv)
    if args.cmd == "notebook":
        from . import notebook_server
        from .project import default_base
        if args.export:
            print(notebook_server.export_html(args.base or default_base(), args.export))
        else:
            notebook_server.serve(args.base, args.port, not args.no_open)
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
        print(run_intake(args.topic, args.query, base=args.base, require_any=args.require))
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
    elif args.cmd == "report":
        if args.check:
            res = report.check_all(args.project)
            for kind, bad in res.items():
                print(f"[{kind}] " + ("OK" if not bad else f"{len(bad)} issue(s)"))
                for b in bad:
                    print("  " + b)
            sys.exit(1 if any(res.values()) else 0)
        print(report.new_report(args.project, args.title or "Analysis report"))


if __name__ == "__main__":
    main()
