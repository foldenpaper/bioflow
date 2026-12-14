"""One review for a project: every BioFlow check in one place, with one result format.

BioFlow grew several checks, each in its own command: the result gate (`gate`), figure checks
(`<fig>.check.json`), report checks (`report --check`), citation checks (`refs check`), the
manuscript check (`paper check`), the result quality checks (`bioflow.quality`) and the decisions waiting
for the user. `review()` reads all of them and adds one check none of them makes, the
reconciliation ("对账"): it compares what the agent *said* in its last answer with what is on
record (tables, run records, files, the reference library, progress.md).

This is the only definition of done: a step is finished when its review has no block
(`review <project> --step plan|run|figures|report|paper`; without --step every section runs). The other
checks (gate, figure checks, report and citation checks, quality) are its sections, not separate steps.

- block  must be fixed, or told to the user plainly, before the work counts as done
- warn   the user should hear about it
- note   for information

`python -m bioflow review <project> [--claims FILE|-] [--since TIME] [--commands FILE]` prints the
review and writes `results/review/latest.json` (plus a line in `results/review/history.jsonl`);
the notebook and the Antigravity cockpit show that file. The Antigravity plugin runs it at the end
of every agent answer with the answer as `--claims`.

The review re-reads files and never changes results, thresholds or decisions.
"""
from __future__ import annotations

import json
import re
import tempfile
from datetime import datetime, timezone
from pathlib import Path

LEVELS = ("block", "warn", "note")
# "Done" is one rule: a step is finished when `review --step <step>` has no block (exit code 0).
# These are the sections each workflow step must pass; claims are added when an answer is given.
STEP_SECTIONS = {
    "plan": ["decisions"],
    "run": ["gate", "quality", "decisions"],
    "figures": ["gate", "figures"],
    "report": ["conclusions", "report", "citations", "decisions"],
    "paper": ["paper", "citations"],
}
DIR = "review"

SECTIONS = {
    "claims": "对账：说的 vs 做的",
    "gate": "结果把关",
    "conclusions": "结论证据",
    "figures": "图检查",
    "report": "报告检查",
    "citations": "引用核对",
    "paper": "论文稿检查",
    "quality": "结果质量",
    "decisions": "等你决定",
}

# what the agent may say about work it did
RAN = re.compile(r"(跑完|跑了|跑通|运行了|运行完|已运行|重跑|重新运行|重新跑|算完|算了一遍|计算了|计算完|分析完|"
                 r"\bran\b|\bre-?ran\b|\bre-?run (?:it|the)|\bcomputed\b|\bexecuted\b|\bI ran\b)", re.I)
DONE_ALL = re.compile(r"(全部完成|都完成了|全部跑完|都跑完|所有步骤|全部做完|已全部|all steps (?:are )?(?:done|complete)|"
                      r"everything is (?:done|complete))", re.I)
PASSED = re.compile(r"(检查(?:都|全部|均)?通过|都通过了|没有问题|没发现问题|无问题|all checks pass|checks? passed|no issues)",
                    re.I)
EXEC_CMD = re.compile(r"(\bpython3?\b|\bRscript\b|\bbioflow\b|\bcolab(?:_monitor)?\b|\bpytest\b|\bjupyter\b|\bbash\b)")
FILE_RE = re.compile(r"(?<![\w/.-])((?:~?/)?(?:[\w.-]+/)*[\w.-]+\.(?:png|pdf|svg|csv|tsv|h5ad|xlsx|docx|md|yaml|json))\b",
                     re.I)
PMID_RE = re.compile(r"\bPMID[:：]?\s*(\d{6,9})\b", re.I)
DOI_RE = re.compile(r"\b(10\.\d{4,9}/[^\s\"'<>()（），。；]+)", re.I)
KEY_RE = re.compile(r"\[@([^\]\s;,]+)")
SKIP_FILES = {"agents.md", "lessons.md", "claude.md", "gemini.md", "readme.md", "style.json", "plan.md", "todo.md",
              "progress.md", "datasets.yaml", "decisions.yaml", "plan.yaml", "report.md", "card.yaml"}


def _item(section, level, msg, fix="", where="", kind=""):
    """`kind`: items of one kind (same section and level) are shown as one line with a count."""
    return {"section": section, "level": level, "msg": msg, "fix": fix, "where": where, "kind": kind}


KIND_LABEL = {"fig_no_check": "图没有检查结果（.check.json）", "fig_fails": "图的作图检查没过",
              "fig_stale": "图比它的检查结果新，检查过期了", "decision": "等你决定的事", "quality": "结果质量的问题",
              "execution": "执行记录与方案审计异常",
              "gate_warn": "结果把关的提醒（要写进图注和报告局限性）",
              "conclusion_contradicted": "结论被结果表推翻", "conclusion_mixed": "结论在数据集之间方向不一致",
              "conclusion_untested": "结论的基因不在任何差异表里", "conclusion_weak": "结论只有不显著的趋势"}


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def parse_since(since) -> float | None:
    """Epoch seconds or ISO time -> epoch seconds."""
    if since in (None, ""):
        return None
    try:
        return float(since)
    except (TypeError, ValueError):
        pass
    try:
        t = datetime.fromisoformat(str(since).replace("Z", "+00:00"))
        return (t if t.tzinfo else t.replace(tzinfo=timezone.utc)).timestamp()
    except ValueError:
        return None


# ---------------------------------------------------------------- existing checks, read in one place
def check_gate(project) -> list[dict]:
    from . import gate
    out = []
    for g in gate.load_all(project):
        for i in g.get("issues") or []:
            lvl = i.get("level")
            if lvl == "block" and not i.get("accepted"):
                out.append(_item("gate", "block", f"{g.get('dataset')}: {i.get('zh') or i.get('en')}", i.get("fix", ""),
                                 f"results/gate/{g.get('dataset')}.json"))
            elif lvl == "warn" or (lvl == "block" and i.get("accepted")):
                out.append(_item("gate", "warn", f"{g.get('dataset')}: {i.get('zh') or i.get('en')}",
                                 "图注和报告的局限性里要写明", f"results/gate/{g.get('dataset')}.json", "gate_warn"))
    return out


def _figures(project) -> list[Path]:
    fdir = Path(project) / "results" / "figures"
    if not fdir.is_dir():
        return []
    skip = {"review", "plot_data", "scripts", "_archive"}
    return [p for p in sorted(fdir.rglob("*.png"))
            if not p.is_symlink() and not skip & set(p.relative_to(fdir).parts[:-1])]


def check_figures(project, since: float | None = None) -> list[dict]:
    out = []
    root = Path(project)
    for png in _figures(project):
        if since is not None and png.stat().st_mtime < since:
            continue
        rel = str(png.relative_to(root))
        chk = png.with_suffix(".check.json")
        if not chk.exists():
            out.append(_item("figures", "block" if since is not None else "warn", f"{png.name} 没有检查结果（.check.json）",
                             "用 bioflow.figures 的 save_figure(check=True) 重新保存", rel, "fig_no_check"))
            continue
        try:
            c = json.loads(chk.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            out.append(_item("figures", "warn", f"{png.name} 的 .check.json 读不了", "重新保存这张图", rel))
            continue
        bad = [str(i) for i in c.get("issues") or [] if not str(i).startswith("note:")]
        if bad:
            out.append(_item("figures", "block", f"{png.name}：{len(bad)} 个作图问题，例如「{bad[0]}」",
                             "按 skills/figures.md 修好后重新保存；不改数值、阈值和顺序", rel, "fig_fails"))
        elif chk.stat().st_mtime + 5 < png.stat().st_mtime:
            out.append(_item("figures", "warn", f"{png.name} 比它的检查结果新，检查过期了", "重新保存并检查", rel, "fig_stale"))
    return out


REPORT_LEVEL = {"errors": "block", "numbers": "block", "directions": "block", "units": "block", "warnings": "warn"}
REPORT_NAME = {"errors": "数字和表格对不上", "xref": "报告提到的图/表找不到", "numbers": "表格里找不到的数字", "directions": "上调/下调方向和表格相反",
               "units": "统计单位用了细胞/spot（伪重复）", "warnings": "提醒"}


def _report_items(section, res: dict, where: str) -> list[dict]:
    out = []
    for kind, bad in res.items():
        if kind == "result checks" or kind not in REPORT_LEVEL:
            continue  # gate blocks are reported once, under 结果把关
        for b in bad:
            k = "xref" if kind == "errors" and str(b).startswith("Missing") else kind
            out.append(_item(section, REPORT_LEVEL[kind], f"{REPORT_NAME[k]}：{b}", "", where, f"report_{k}"))
    return out


CITE_LEVEL = {"retracted": "block", "not_in_library": "block", "unsupported": "block", "numbered": "block",
              "not_verified": "warn", "needs_judgement": "warn", "raw_ids": "warn", "unverified_marks": "warn"}
CITE_NAME = {"retracted": "引用了已撤稿文章", "not_in_library": "引用的条目不在文献库", "unsupported": "引用不支持这句话",
             "numbered": "手写编号引用 [n]，要改成 [@key]", "not_verified": "文献还没在 PubMed/Crossref 核实",
             "needs_judgement": "还没判断引用是否支持这句话（refs support）", "raw_ids": "正文直接写了 PMID/DOI（refs normalize）",
             "unverified_marks": "标了 UNVERIFIED 的行"}


def _cite_items(section, res: dict, where: str) -> list[dict]:
    return [_item(section, CITE_LEVEL.get(k, "warn"), f"{CITE_NAME.get(k, k)}：{x}", "", where, f"cite_{k}")
            for k, v in res.items() for x in v]


def check_report(project) -> tuple[list[dict], list[dict]]:
    from . import refs, report
    f = Path(project) / "report" / "report.md"
    if not f.exists():
        return [], []
    rep = _report_items("report", report.check_all(project, f), "report/report.md")
    cites = []
    md = f.read_text(encoding="utf-8")
    if KEY_RE.search(md) or refs.library(project):
        cites = _cite_items("citations", refs.check(project, md), "report/report.md")
    return rep, cites


def check_paper(project) -> list[dict]:
    from . import paper
    if not paper.exists(project):
        return []
    try:
        res = paper.check(project)
    except FileNotFoundError:
        return []
    where = str(paper.version_path(project).relative_to(Path(project)))
    out = _report_items("paper", {k: v for k, v in res.items() if k in REPORT_LEVEL}, where)
    out += _cite_items("paper", {k[5:]: v for k, v in res.items() if k.startswith("cite_")}, where)
    out += [_item("paper", "warn", f"还没填的 AGENT 项：{x}", "", where) for x in res.get("agent_items", [])]
    out += [_item("paper", "warn", f"未核实：{x}", "", where) for x in res.get("unverified", [])]
    out += [_item("paper", "note", f"用户批注待处理：{x}", "", where) for x in res.get("open_comments", [])]
    return out


def check_quality(project) -> list[dict]:
    """Result quality checks on each finished dataset (bioflow.quality): suggested fixes, never applied."""
    from . import quality
    out = [_item("quality", i["level"], f"{i['dataset']}: {i['msg']}", i["fix"],
                 f"results/summary/{i['dataset']}.json", "quality") for i in quality.check_project(project)]
    return out + check_execution(project)


def check_execution(project) -> list[dict]:
    """Keep failed, missing, or parameter-mismatched calls visible even when the recipe wrote a summary."""
    from .execution_audit import latest_audits

    labels = {"failed": "调用失败", "missing": "没有执行记录", "changed": "方法代码与预览不一致",
              "param_mismatch": "实际运行参数与方案不一致",
              "extra": "出现方案之外的调用", "not_run": "运行中断，未执行", "skipped": "已跳过"}
    items = []
    for path, audit, selected in latest_audits(project):
        where = path.relative_to(project).as_posix()
        if "error" in audit:
            items.append(_item("quality", "block", f"无法核对执行记录 {audit['error']}",
                               "请检查运行状态和步骤日志", where, "execution"))
            continue
        for ds in audit.get("failed_datasets", []):
            if ds in selected:
                items.append(_item("quality", "block", f"{ds} 运行中断", "请检查运行日志", where, "execution"))
        for row in audit["steps"]:
            status, ds = row["status"], row["dataset"]
            step_label = row.get("step") or row.get("card")
            if ds in selected:
                for field, info in (row.get("unverifiable_params") or {}).items():
                    if isinstance(info, dict) and info.get("reason") in ("missing_runtime_provenance", "unrecorded_params"):
                        is_unrec = info.get("reason") == "unrecorded_params"
                        items.append(
                            _item(
                                "quality",
                                "warn",
                                (
                                    f"{ds} / {step_label} 缺少实际调用记录参数，无法核验参数一致性: {field}"
                                    if is_unrec
                                    else f"{ds} / {step_label} 动态参数缺少可核验的运行期值或来源: {field}"
                                ),
                                (
                                    "请确保步骤日志完整记录实际传入的参数"
                                    if is_unrec
                                    else "请通过 provenance.note_runtime_param 或 RuntimeValue 记录动态参数值与来源"
                                ),
                                where,
                                "",
                            )
                        )
            if status not in labels or (ds not in selected and status != "extra"):
                continue
            label = f"{ds} / {step_label} {labels[status]}"
            if status == "param_mismatch" and row.get("param_mismatches"):
                details = ", ".join(
                    f"{m['field']} (预期 {m.get('expected')!r}, 实际 {m.get('actual')!r})"
                    for m in row["param_mismatches"]
                )
                label += f": {details}"
            elif row.get("reason"):
                label += f" ({row['reason']})"
            level = "warn" if status == "skipped" else "block"
            kind = "" if status == "param_mismatch" else "execution"
            items.append(_item("quality", level, label, "请对照方案、决策和步骤日志核查", where, kind))
    return items


def check_conclusions(project) -> list[dict]:
    """结论卡: a claim the tables contradict blocks; a mixed or untested one is a warning."""
    from . import conclusions as cc
    res = cc.check(project)
    where = "results/conclusions/conclusions.md"
    lvl = {"contradicted": "block", "mixed": "warn", "untested": "warn", "weak": "note"}
    fix = {"contradicted": "结果表显著相反：改写或删掉这条结论，不要写进报告",
           "mixed": "数据集之间方向不一致：报告里写清楚哪个支持、哪个相反",
           "untested": "基因不在任何差异表里：先分析，或从结论里去掉",
           "weak": "只有不显著的趋势：报告里只能写成趋势"}
    return [_item("conclusions", lvl[c["level"]], f"{c['id']} {c['claim']}：{c['label']}", fix[c["level"]], where,
                  f"conclusion_{c['level']}") for c in res["cards"] if c["level"] in lvl]


def check_decisions(project) -> list[dict]:
    from . import decisions
    return [_item("decisions", "warn", f"{d.get('title', d.get('key'))}（推荐：{d.get('recommended', '-')}）",
                  "原样转告用户，用户回答后 `bioflow decisions <项目> --resolve KEY OPTION`", "decisions.yaml",
                  "decision")
            for d in decisions.pending(project)]


# ---------------------------------------------------------------- reconciliation: said vs done
def _runs_since(project, since: float) -> list[str]:
    rdir = Path(project) / "results" / "runs"
    out = []
    if not rdir.is_dir():
        return out
    for rj in rdir.glob("*/run.json"):
        try:
            started = parse_since(json.loads(rj.read_text(encoding="utf-8")).get("started"))
        except (OSError, ValueError):
            started = None
        if (started or rj.stat().st_mtime) >= since - 1:
            out.append(rj.parent.name)
    return out


SEARCH_DIRS = ("results", "report", "paper", "literature", "adhoc", "scripts", "topics")


def _find_file(project: Path, name: str) -> bool:
    """A named file exists at that path, or by its name in the folders results are written to."""
    if (project / name).exists() or Path(name).expanduser().is_absolute() and Path(name).expanduser().exists():
        return True
    base = Path(name).name
    for d in SEARCH_DIRS:
        if (project / d).is_dir() and next((project / d).rglob(base), None) is not None:
            return True
    return False


def _number_text(claims: str) -> str:
    """Keep sentences that read like result statements; drop code, paths and version numbers."""
    t = re.sub(r"```.*?```", "", claims, flags=re.S)
    t = re.sub(r"`[^`]*`", "", t)
    t = re.sub(r"https?://\S+", "", t)
    return t


def check_claims(project, claims: str, since: float | None = None, commands: list[str] | None = None,
                 other: list[dict] | None = None) -> list[dict]:
    """Compare the agent's answer with the record. `other` = items from the other sections."""
    from . import notebook as nb, refs, report
    project = Path(project)
    out = []
    if not claims or not claims.strip():
        return out
    text = _number_text(claims)

    # 1. numbers, directions and units against results/tables (the report checks, run on the answer)
    if (project / "results" / "tables").is_dir():
        with tempfile.TemporaryDirectory() as td:
            f = Path(td) / "answer.md"
            f.write_text(text, encoding="utf-8")
            # each check reads every table (slow on Google Drive): run it only when the answer says that kind of thing
            facts = report.check_contextual_facts(project, f) if re.search(r"[=＝%]", text) else []
            for v in facts:
                out.append(_item("claims", "block", f"回答说 {v['metric']} = {v['value']}，表格里对不上：{v['sentence'][:120]}",
                                 "改成表格里的数，或删掉这句"))
            dirs = report.check_directions(project, f) if re.search(report.UP_WORDS + "|" + report.DOWN_WORDS, text, re.I) else []
            for x in dirs:
                m = re.search(r"(\S+) described as (up|down) but log2FoldChange is (\w+) in (.+)$", x)
                msg = (f"回答说 {m.group(1)} {'上调' if m.group(2) == 'up' else '下调'}，但差异表里 log2FoldChange 是"
                       f"{'负' if m.group(3) == 'negative' else '正'}的（{m.group(4).replace('all significant tables', '所有显著的表')}）"
                       if m else f"回答里的上调/下调和差异表相反（{x}）")
                out.append(_item("claims", "block", msg, "按 log2FoldChange 的正负改"))
            units = report.check_units(project, f) if re.search(r"\bn\s*=|显著|significan|\bp\s*[<=≤]|padj|FDR", text, re.I) else []
            for x in units:
                out.append(_item("claims", "block", f"回答里的统计单位有问题（{x}）", "用生物学重复数，或说明只是描述"))
            nums = report.check_numbers(project, f) if re.search(r"\d{2,}|\d\.\d", text) else []
            for x in nums[:8]:
                out.append(_item("claims", "warn", f"回答里的数字在结果表里找不到（{x}）", "核对来源；不是结果数字可忽略"))

    # 2. "I ran it" with nothing on record
    if since is not None and RAN.search(text):
        runs = _runs_since(project, since)
        cmds = [c for c in (commands or []) if EXEC_CMD.search(c)
                and not re.search(r"(?:^|\s)--(?:dry-run|probe)(?:\s|$)", c)]
        if not runs and not cmds:
            m = RAN.search(text)
            out.append(_item("claims", "block", f"回答说「{m.group(0)}」，但这次对话没有任何运行记录（没有执行过命令，"
                                                "results/runs 里也没有新运行）", "真的去跑，或改口说明没有运行"))

    # 3. files the answer names that do not exist
    missing = []
    for name in dict.fromkeys(m.group(1) for m in FILE_RE.finditer(claims)):
        if Path(name).name.lower() in SKIP_FILES or name.startswith(("http", "www.")):
            continue
        if Path(name).suffix.lower() in (".md", ".yaml", ".json") and not name.startswith(SEARCH_DIRS):
            continue  # repo docs, skills and configs are not project outputs
        if not _find_file(project, name):
            missing.append(name)
    for name in missing[:8]:
        out.append(_item("claims", "block", f"回答提到的文件 {name} 在项目里找不到", "给出真实路径，或说明还没生成"))

    # 4. citations the library does not hold
    lib = refs.by_key(project)
    for k in dict.fromkeys(KEY_RE.findall(claims)):
        if k not in lib:
            out.append(_item("claims", "block", f"回答引用了 [@{k}]，文献库里没有", "用 `bioflow refs add <PMID|DOI>` 入库核实"))
    known_pmid = {str(e.get("pmid")) for e in lib.values() if e.get("pmid")}
    known_doi = {refs.norm_doi(e.get("doi")) for e in lib.values() if e.get("doi")}
    for p in dict.fromkeys(PMID_RE.findall(claims)):
        if p not in known_pmid:
            out.append(_item("claims", "warn", f"回答里的 PMID {p} 还没入库核实", "`bioflow refs add` 核实后再当证据用"))
    for d in dict.fromkeys(x.rstrip(".,;") for x in DOI_RE.findall(claims)):
        if refs.norm_doi(d) not in known_doi:
            out.append(_item("claims", "warn", f"回答里的 DOI {d} 还没入库核实", "`bioflow refs add` 核实后再当证据用"))

    # 5. "all done" while progress.md still has open steps
    if DONE_ALL.search(text):
        prog = nb.read_progress(project)
        open_ = [f"{ds} {r['label']}（{r['status']}）" for ds, rows in prog["datasets"].items() for r in rows
                 if r["status"] in ("running", "failed")]
        if open_:
            out.append(_item("claims", "block", "回答说全部完成，但 progress.md 里还有没完成的步骤：" + "；".join(open_[:5]),
                             "如实说明哪些步骤没完成"))

    # 6. "checks pass" while a check still blocks
    if PASSED.search(text):
        blocks = [i for i in other or [] if i["level"] == "block"]
        if blocks:
            out.append(_item("claims", "block", f"回答说检查通过/没有问题，但审稿还有 {len(blocks)} 个必须修的问题，"
                                                f"例如「{blocks[0]['msg'][:80]}」", "如实告诉用户"))
    return out


# ---------------------------------------------------------------- the review
def group(items: list[dict], examples: int = 2) -> list[dict]:
    """One line per kind: 28 figures without a check become one line with ×28 and two examples."""
    out, at = [], {}
    for i in items:
        k = i.get("kind")
        key = (i["section"], i["level"], k)
        if not k or key not in at:
            if k:
                at[key] = len(out)
            out.append({**i, "count": 1, "examples": [i["msg"]]})
            continue
        g = out[at[key]]
        g["count"] += 1
        if len(g["examples"]) < examples:
            g["examples"].append(i["msg"])
    for g in out:
        if g["count"] > 1:
            label = KIND_LABEL.get(g["kind"]) or REPORT_NAME.get(g["kind"][7:]) or CITE_NAME.get(g["kind"][5:]) or g["kind"]
            g["msg"] = f"{label} ×{g['count']}，例如：" + "；".join(e.split("：", 1)[-1] for e in g["examples"])
            g["where"] = ""
    return out


def verdict(items: list[dict]) -> str:
    lv = {i["level"] for i in items}
    return "block" if "block" in lv else "warn" if "warn" in lv else "pass"


def review(project, claims: str | None = None, since=None, commands: list[str] | None = None,
           recheck_gate: bool = False, save: bool = True, only=None) -> dict:
    """`only`: section ids to run (default all); the plugin skips report/paper when they did not change."""
    project = Path(project)
    want = set(only or SECTIONS)
    t = parse_since(since)
    items: list[dict] = []
    errors: list[str] = []
    failures = []

    def run(name, fn):
        try:
            res = fn()
        except Exception as e:  # noqa: BLE001  one broken check must not hide the others
            errors.append(f"{SECTIONS.get(name, name)}：{type(e).__name__}: {e}")
            failures.append(_item(name, "block", errors[-1], "修复检查错误后重新运行"))
            return []
        return res

    def run_if(name, fn, _empty=None):
        return run(name, fn) if name in want else []

    if recheck_gate:
        from . import gate
        run("gate", lambda: gate.recheck(project))
    items += run_if("gate", lambda: check_gate(project), [])
    items += run_if("conclusions", lambda: check_conclusions(project), [])
    items += run_if("figures", lambda: check_figures(project, t), [])
    rep, cites = (run("report", lambda: check_report(project)) or ([], [])) if want & {"report", "citations"} else ([], [])
    items += rep + cites
    items += run_if("paper", lambda: check_paper(project), [])
    items += run_if("quality", lambda: check_quality(project), [])
    items += run_if("decisions", lambda: check_decisions(project), [])
    skipped = [x for x in SECTIONS if x not in want and x != "claims"]
    if skipped:  # keep what the last full review found for the sections not run now
        prev = latest(project) or {}
        items += [{**i, "carried": True} for i in prev.get("items") or [] if i.get("section") in skipped]
    if claims and "claims" in want:
        items = run("claims", lambda: check_claims(project, claims, t, commands, items)) + items
    items.extend(failures)
    order = {s: i for i, s in enumerate(SECTIONS)}
    items.sort(key=lambda i: (order.get(i["section"], 99), LEVELS.index(i["level"])))
    res = {"project": _topic_id(project), "time": _now(), "verdict": verdict(items),
           "counts": {lv: sum(1 for i in items if i["level"] == lv) for lv in LEVELS},
           "since": t, "reconciled": bool(claims) and "claims" in want and not errors, "items": items,
           "skipped": [x for x in SECTIONS if x not in want], "groups": group(items), "errors": errors,
           "sections": {s: SECTIONS[s] for s in SECTIONS}}
    if save:
        write(project, res)
    return res


def _topic_id(project: Path) -> str:
    try:
        from .project import topic_id
        return topic_id(project)
    except Exception:  # noqa: BLE001
        return project.name


def write(project, res: dict) -> Path:
    d = Path(project) / "results" / DIR
    d.mkdir(parents=True, exist_ok=True)
    f = d / "latest.json"
    f.write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    with open(d / "history.jsonl", "a", encoding="utf-8") as h:
        h.write(json.dumps({"time": res["time"], "verdict": res["verdict"], "counts": res["counts"],
                            "reconciled": res["reconciled"]}, ensure_ascii=False) + "\n")
    return f


def latest(project) -> dict | None:
    f = Path(project) / "results" / DIR / "latest.json"
    try:
        return json.loads(f.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


ICON = {"block": "✗", "warn": "!", "note": "·"}
VERDICT = {"block": "有必须修的问题", "warn": "有要告诉用户的提醒", "pass": "全部通过"}


def format_text(res: dict, limit: int | None = None) -> str:
    c = res["counts"]
    lines = [f"BioFlow 审稿 · {res['project']} · {VERDICT[res['verdict']]}"
             f"（必须修 {c['block']} · 提醒 {c['warn']} · 备注 {c['note']}）"
             + ("" if res.get("reconciled") else " · 未对账（没有给回答文本）")]
    shown = 0
    cur = None
    rows = res.get("groups") or group(res["items"])
    for i in rows:
        if limit is not None and shown >= limit:
            lines.append(f"…还有 {len(rows) - shown} 条，完整结果在 results/review/latest.json")
            break
        if i["section"] != cur:
            cur = i["section"]
            lines.append(f"[{SECTIONS.get(cur, cur)}]")
        lines.append(f"  {ICON[i['level']]} {i['msg']}" + (f" → {i['fix']}" if i.get("fix") else "")
                     + (f"  ({i['where']})" if i.get("where") else ""))
        shown += 1
    for e in res.get("errors") or []:
        lines.append(f"  ? 这项检查没跑成：{e}")
    return "\n".join(lines)
