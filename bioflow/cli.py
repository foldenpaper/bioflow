"""Command line: python -m bioflow <command> ..."""
from __future__ import annotations

import json
import sys

from . import methods, report, search
from .project import run_intake


REPORT_CMDS = ("draft", "check", "conclude", "export", "new")
# old command -> new one; the old form still works for one version and says so on stderr
MOVED = {"draft": ["report", "draft"], "export": ["report", "export"], "conclude": ["report", "conclude"],
         "archive": ["fig", "archive"]}


def _legacy(argv: list[str]) -> list[str]:
    """Rewrite commands that moved in 0.50.0 (report draft, fig archive ...)."""
    if not argv:
        return argv
    head, rest = argv[0], argv[1:]
    new = None
    if head in MOVED:
        new = MOVED[head] + rest
    elif head == "report" and rest and rest[0] not in REPORT_CMDS + tuple(VERB_SUBS["report"]) \
            and rest[0] not in ("-h", "--help"):
        new = ["report", "check" if "--check" in rest else "new"] + [x for x in rest if x != "--check"]
    if new is None:
        return argv
    print(f"[bioflow] `bioflow {' '.join(argv[:2])}` is now `bioflow {' '.join(new[:3])}` "
          "(the old form goes away in the next version)", file=sys.stderr)
    return new


# The agent's whole surface: nine verbs. `bioflow <verb> <sub> ...` is routed to the command that does
# the work; those commands still answer under their own names (scripts, the notebook, CI) but are not
# listed for agents. Maintenance commands for people and CI are under `bioflow dev`.
VERBS = {
    "status": ("1-second snapshot of every project or one", "[project] | edits <project> | note <what> ..."),
    "plan": ("intake, dataset profiles, plan.yaml, method cards", "<project> [--gse ..] [--check] | intake | profile | "
             "cards | method | topic"),
    "run": ("run an approved plan or use the Baidu-backed SSH workspace", "<project> [--report] [--quick] | adhoc | synthesize | ssh"),
    "decide": ("decisions waiting for the user; record an answer", "<project> [--resolve KEY OPTION]"),
    "review": ("the one definition of done: every check + reconciling an answer",
               "<project> [--step plan|run|figures|report|paper] [--claims FILE|-] | gate"),
    "report": ("report, figures, manuscript, references", "draft | conclude | export | new | fig | paper | refs"),
    "origin": ("where an output came from; earlier runs", "<project> <file> [--chain] | runs | show | env | compare | rerun"),
    "learn": ("literature watch, lessons and card proposals (wait for the user)", "watch | inbox | propose-lesson | "
              "challenge | propose-check | ingest | seen | window"),
    "colab": ("Colab VM through the colab CLI (never auto-stopped)", "new | run | env | status | end | orphans | drive | allocations | baidu | sync"),
}
VERB_SUBS = {
    "status": {"edits": ["edits"], "note": ["note"]},
    "plan": {"intake": ["intake"], "profile": ["profile"], "cards": ["methods"], "method": ["method"],
             "topic": ["topic"], "draft": ["plan"]},
    "run": {"adhoc": ["adhoc"], "synthesize": ["synthesize"]},
    "decide": {},
    "review": {"gate": ["gate"]},
    "report": {"fig": ["fig"], "figures": ["fig"], "paper": ["paper"], "refs": ["refs"]},
    "origin": {"trace": ["trace"], **{k: ["repro", k] for k in ("runs", "show", "env", "compare", "rerun")}},
    "learn": {},
    "colab": {"baidu": ["baidu"]},
}
DEV = {"verify-official": "check cards call their official package the official way",
       "bench": "score method cards on data with a known answer", "methods": "--check | --index | --preview | --tuning",
       "doctor": "environment and project health", "cache": "stage checkpoints", "notebook": "open the web notebook",
       "library": "user resource library", "zh": "Chinese display layer", "install-agent": "install the Antigravity plugin",
       "mcp": "stdio MCP server", "pubmed": "PubMed search", "geo": "GEO search",
       "locate": "where projects are: --check | --stamp | --find ID (group folders, duplicate IDs)",
       "datalink": "top-level Drive data folders: check | find NAME | relink NAME PATH | list"}


def verb_help() -> str:
    w = max(map(len, VERBS))
    lines = ["usage: python -m bioflow <verb> ...", "", "verbs:"]
    lines += [f"  {v:<{w}}  {d}\n  {'':<{w}}    {u}" for v, (d, u) in VERBS.items()]
    lines += ["", "`bioflow <verb> -h` for one verb; `bioflow dev` lists maintenance commands (people, CI)."]
    return "\n".join(lines)


def _route(argv: list[str]) -> list[str]:
    """`<verb> <sub> ...` -> the command that does it; anything else is left as it is."""
    if not argv:
        return argv
    head, rest = argv[0], argv[1:]
    if head == "decide":
        return ["decisions", *rest]
    if head == "dev":
        return rest
    subs = VERB_SUBS.get(head) or {}
    if rest and rest[0] in subs:
        return subs[rest[0]] + rest[1:]
    if head == "plan" and rest[:1] == ["check"]:
        return ["plan", *rest[1:], "--check"]
    return argv


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] in ("-h", "--help", "help") and argv[1:] != ["all"]:
        print(verb_help())
        return
    if argv == ["dev"] or argv[:2] in (["dev", "-h"], ["dev", "--help"]):
        print("maintenance commands (people and CI; agents use the verbs):\n"
              + "\n".join(f"  {k:<16} {v}" for k, v in DEV.items()))
        return
    if argv[:2] in (["run", "ssh"], ["colab", "sync"]):
        import subprocess
        from . import cloud, ssh
        try:
            rc = (ssh if argv[0] == "run" else cloud).main(argv[2:])
        except (RuntimeError, OSError, ValueError, subprocess.SubprocessError) as exc:
            sys.exit(f"BioFlow: {exc}")
        if rc:
            sys.exit(rc)
        return
    if argv[0] == "colab" and (len(argv) < 2 or argv[1] not in VERB_SUBS["colab"]):
        from . import colab_monitor
        return colab_monitor.main(argv[1:])
    if argv[0] == "help":
        argv = ["--help"]
    argv = _legacy(_route(argv))
    from .cli_parser import build_parser
    args = build_parser().parse_args(argv)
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
    if args.cmd == "locate":
        return _locate_cmd(args)
    if args.cmd == "datalink":
        return _datalink_cmd(args)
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
        only = args.only.split(",") if args.only else None
        if args.step:
            only = rv.STEP_SECTIONS[args.step] + (["claims"] if claims else []) + (only or [])
        res = rv.review(proj, claims=claims, since=args.since, commands=cmds, recheck_gate=args.recheck,
                        save=not args.no_save, only=only)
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
        from . import plan as pl
        if args.json and not args.dry_run:
            sys.exit("run --json requires --dry-run")
        if args.dry_run:
            import yaml
            from . import execution
            try:
                doc = pl.load(args.project)
            except (OSError, UnicodeError, yaml.YAMLError) as exc:
                prepared = execution.PreparedRun([], [], [f"cannot read plan.yaml: {exc}"], [])
            else:
                prepared = execution.prepare(doc, args.project, only=args.only, force=args.force)
            if args.json:
                print(json.dumps(prepared.preview(), indent=2, ensure_ascii=False, default=str))
            else:
                print(execution.format_preview(prepared))
            sys.exit(1 if prepared.problems else 0)
        if args.probe:
            from . import probe
            res = probe.probe_plan(pl.load(args.project), args.project)
            print(probe.format_text(res))
            sys.exit(1 if res["status"] == "block" else 0)
        from . import recipes
        res = recipes.run_plan(args.project, pl.load(args.project), args.data, args.only,
                               args.quick, args.force,
                               checkpoint=args.checkpoint, resume=args.resume)
        print(json.dumps({k: {kk: v.get(kk) for kk in ("n_cells", "n_spots", "de_order")}
                          for k, v in res.items()}, indent=2, default=str))
        if args.report:
            from . import decisions as dc, draft
            print(draft.draft_report(args.project))
            if dc.pending(args.project):
                print("report drafted with a 'waiting for decisions' banner; answer them and re-run")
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
            for f in methods.sync_skill_cards():
                print(f"wrote {f}")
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
                  "run `bioflow report fig redraw` to redraw existing figures")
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
    zh = {"unverified": "旧指纹不足以确认", "identical": "完全相同", "same_numbers": "数值相同（文件字节不同）", "same_data": "图的数据相同",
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


def _locate_cmd(args) -> None:
    """`dev locate`: where each project ID lives (group folders), duplicates, IDs to stamp."""
    from pathlib import Path
    from . import locate as L
    from .project import default_base
    base = Path(args.base) if args.base else default_base()
    if args.find:
        try:
            p = L.locate(base, args.find)
        except (L.ProjectNotFound, L.DuplicateProjectError) as e:
            sys.exit(f"BioFlow: {e}")
        print(p)
        return
    if args.stamp:
        ids = L.stamp_ids(base, dry_run=args.dry_run)
        print(("将写入" if args.dry_run else "已写入") + f" id：{len(ids)} 个课题" + (("\n  " + "\n  ".join(ids)) if ids else ""))
        return
    rep = L.check(base)
    if not args.dry_run:
        L.refresh(base)
    if args.json:
        print(json.dumps(rep, ensure_ascii=False, indent=2))
    else:
        print(f"课题根目录 {rep['base']}")
        print(f"{len(rep['projects'])} 个课题，{len(rep['groups'])} 个分组文件夹" +
              (f"（{', '.join(rep['groups'])}）" if rep["groups"] else ""))
        for pid, rel in sorted(rep["projects"].items()):
            print(f"  {pid:44} {rel}")
        for pid, rels in rep["duplicates"].items():
            print(f"FAIL  重复 ID {pid}: {' ; '.join(rels)}")
        if rep["unstamped"]:
            print(f"WARN  {len(rep['unstamped'])} 个课题的 project.json 还没有 id（改名前先运行 dev locate --stamp）：" +
                  ", ".join(rep["unstamped"]))
        for k, v in rep["stale_index"].items():
            print(f"INFO  索引已过期 {k} -> {v}（已重建）" if not args.dry_run else f"INFO  索引过期 {k} -> {v}")
    if args.check and rep["duplicates"]:
        raise SystemExit(1)


def _datalink_cmd(args) -> None:
    """`dev datalink`: top-level Drive data folders referenced by ledgers and scripts."""
    from pathlib import Path
    from . import datalinks as D
    from .project import default_base
    base = Path(args.base) if args.base else default_base()
    if args.action == "list":
        for k, v in sorted(D.read_links(base).items()):
            print(f"{k}  ->  MyDrive/{v}")
        return
    if args.action == "find":
        if not args.name:
            sys.exit("BioFlow: dev datalink find NAME")
        hits = D.find(args.name, base)
        for h in hits:
            print("MyDrive/" + h)
        if len(hits) == 1 and not args.dry_run and D.current(args.name, base) != hits[0]:
            D.relink(args.name, hits[0], base)
            print(f"已登记 {args.name} -> MyDrive/{hits[0]}")
        elif len(hits) > 1:
            print("找到多处，请用 dev datalink relink NAME PATH 指定")
        elif not hits:
            raise SystemExit(1)
        return
    if args.action == "relink":
        if not args.name or not args.path:
            sys.exit("BioFlow: dev datalink relink NAME PATH（PATH 相对 MyDrive）")
        rel = args.path.replace("\\", "/")
        rel = rel.split("MyDrive/", 1)[1] if rel.startswith("MyDrive/") else rel
        print(D.relink(args.name, rel, base))
        return
    rep = D.check(base, heal=not args.dry_run)
    if args.json:
        print(json.dumps(rep, ensure_ascii=False, indent=2))
    else:
        print(f"MyDrive: {rep['mydrive'] or '（未找到）'}")
        for k, v in sorted(rep["links"].items()):
            print(f"  链接 {k} -> MyDrive/{v}")
        for m in rep["missing_links"]:
            print(f"FAIL  链接失效 {m['name']} -> MyDrive/{m['to']}")
        for r in rep["refs"]:
            tag = {"ok": "PASS", "moved": "PASS", "missing": "FAIL"}.get(r["state"], "WARN")
            print(f"{tag:5} {r['project']} · {r['dataset']}: {r['source']}" +
                  (f"  -> {r['now']}" if r["state"] == "moved" else ""))
    if any(r["state"] == "missing" for r in rep["refs"]) or rep["missing_links"]:
        raise SystemExit(1)
