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

    args = ap.parse_args(argv)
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
