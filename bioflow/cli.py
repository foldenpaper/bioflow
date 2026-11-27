"""Command line: python -m bioflow.cli <command> ..."""
from __future__ import annotations

import argparse
import json

from . import datasets, literature, methods
from .intake import run_intake


def main(argv=None):
    ap = argparse.ArgumentParser(prog="bioflow")
    sub = ap.add_subparsers(dest="cmd", required=True)

    a = sub.add_parser("intake", help="literature + dataset discovery -> analysis_plan.md")
    a.add_argument("topic")
    a.add_argument("--query", required=True, help="PubMed/GEO query, English")
    a.add_argument("--base", default="projects")
    a.add_argument("--require", nargs="*", help="dataset must mention one of these terms, e.g. liver hepatic")

    a = sub.add_parser("pubmed")
    a.add_argument("query")
    a.add_argument("-n", type=int, default=10)
    a.add_argument("--years", type=int, default=5)
    a.add_argument("--reviews", action="store_true")

    a = sub.add_parser("geo")
    a.add_argument("query")
    a.add_argument("--modality", choices=list(datasets.MODALITY_QUERY))
    a.add_argument("--organism")
    a.add_argument("-n", type=int, default=20)

    a = sub.add_parser("methods", help="search method cards")
    a.add_argument("--modality")
    a.add_argument("--slot")
    a.add_argument("--keyword")

    sub.add_parser("build-catalog", help="validate cards and rebuild methods/catalog.yaml")

    args = ap.parse_args(argv)
    if args.cmd == "intake":
        print(run_intake(args.topic, args.query, base=args.base, require_any=args.require))
    elif args.cmd == "pubmed":
        for p in literature.search_pubmed(args.query, args.n, args.years, args.reviews):
            print(f"{p.pmid}\t{p.year}\t{p.journal}\t{p.title}")
    elif args.cmd == "geo":
        for g in datasets.search_geo(args.query, args.modality, args.organism, args.n):
            print(f"{g.accession}\t{g.modality}\t{g.organism}\t{g.n_samples}\t{g.title}")
    elif args.cmd == "methods":
        for c in methods.search(args.modality, args.slot, args.keyword):
            print(f"{c['id']}\t{c['slot']}\t{c['tier']}\t{c['title']}")
    elif args.cmd == "build-catalog":
        idx = methods.build_catalog()
        print(json.dumps({"card_count": idx["card_count"]}))


if __name__ == "__main__":
    main()
