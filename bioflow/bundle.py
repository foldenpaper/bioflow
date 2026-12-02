"""Assemble a journal submission bundle from the current manuscript and recorded figure provenance."""

from __future__ import annotations

import csv
import json
import os
import re
import shutil
import tempfile
from pathlib import Path

from . import gate, paper, provenance, refs, report


def _safe_walk_files(folder: Path, root: Path, *, skip_parts: set[str] | None = None) -> tuple[list[Path], list[str]]:
    """Walk `folder` without following symlinks; return `(safe_files, rejected_rel_paths)`."""
    safe: list[Path] = []
    rejected: list[str] = []
    if not folder.exists():
        return safe, rejected
    if folder.is_symlink() or not folder.resolve().is_relative_to(root):
        return safe, [str(folder.name)]
    skip = skip_parts or set()
    for dirpath, dirnames, filenames in os.walk(folder, followlinks=False):
        cur = Path(dirpath)
        rel_dir_parts = cur.relative_to(folder).parts if cur != folder else ()
        kept_dirs = []
        for d in sorted(dirnames):
            dp = cur / d
            if d in skip:
                continue
            if dp.is_symlink() or not dp.resolve().is_relative_to(root):
                rejected.append((dp.relative_to(root) if dp.is_relative_to(root) else dp).as_posix())
                continue
            kept_dirs.append(d)
        dirnames[:] = kept_dirs
        if any(p in skip for p in rel_dir_parts):
            continue
        for fn in sorted(filenames):
            fp = cur / fn
            if fp.is_symlink():
                rejected.append(fp.relative_to(root).as_posix())
                continue
            resolved = fp.resolve()
            if not resolved.is_file() or not resolved.is_relative_to(root):
                rejected.append(fp.name)
                continue
            safe.append(fp)
    return safe, rejected


def _tables(base: Path, name: str, rows: list[tuple[str, str, Path]]) -> None:
    try:
        from openpyxl import Workbook
    except ImportError:
        folder = base / name
        folder.mkdir(parents=True, exist_ok=True)
        with (folder / "README.csv").open("w", newline="", encoding="utf-8") as out:
            writer = csv.writer(out)
            writer.writerow(["Panel", "Input", "SHA256", "Copy"])
            for i, (panel, rel, path) in enumerate(rows, 1):
                dest = folder / f"{i}_{path.name}"
                shutil.copyfile(path, dest)
                writer.writerow([panel, rel, provenance.sha256(path), dest.name])
        if name == "Source_Data":
            shutil.make_archive(str(folder), "zip", folder)
            shutil.rmtree(folder)
        return

    book = Workbook()
    cover = book.active
    cover.title = "README"
    cover.append(["Panel", "Input", "SHA256", "Sheet"])
    for i, (panel, rel, path) in enumerate(rows, 1):
        title = re.sub(r"[^\w -]", "_", str(panel))[:24] or "Sheet"
        sheet = book.create_sheet(f"{i}_{title}")
        with path.open(encoding="utf-8-sig", errors="replace", newline="") as f:
            sep = "\t" if path.suffix.lower() == ".tsv" else ","
            for row in csv.reader(f, delimiter=sep):
                sheet.append(row)
                for cell in sheet[sheet.max_row]:
                    if cell.data_type == "f":
                        cell.data_type = "s"
        cover.append([panel, rel, provenance.sha256(path), sheet.title])
    book.save(base / f"{name}.xlsx")


def _sources(node: dict):
    for child in node.get("from", []):
        yield child
        yield from _sources(child)


def _latex(text: str) -> str:
    chars = {
        "&": r"\&",
        "%": r"\%",
        "$": r"\$",
        "#": r"\#",
        "_": r"\_",
        "{": r"\{",
        "}": r"\}",
        "~": r"\textasciitilde{}",
        "^": r"\textasciicircum{}",
        "\\": r"\textbackslash{}",
    }
    parts = []
    pos = 0
    for m in refs.CITE.finditer(text):
        parts.extend((
            "".join(chars.get(c, c) for c in text[pos:m.start()]),
            r"\cite{" + ",".join(refs.keys_in(m[1])) + "}",
        ))
        pos = m.end()
    return "".join(parts) + "".join(chars.get(c, c) for c in text[pos:])


def _safe_tex_asset(asset: Path) -> str:
    clean = re.sub(r"[{}\\#%]", "_", asset.as_posix())
    return r"\includegraphics[width=\linewidth]{\detokenize{" + clean + "}}"


def build(project, style: str = "vancouver", zip_output: bool = False) -> Path:
    try:
        from docx import Document
        from docx.shared import Inches
    except ImportError as exc:
        raise RuntimeError(
            "python-docx is required for `bioflow paper bundle`; install with `pip install 'bioflow[paper]'`"
        ) from exc

    root = Path(project).resolve()
    target = paper.folder(root) / "submission_bundle"
    target.parent.mkdir(parents=True, exist_ok=True)
    md = refs._strip_comments(paper.text(root))
    lib = refs.library(root)

    fig_root = root / "results" / "figures"
    fig_files, rejected_figs = _safe_walk_files(
        fig_root, root, skip_parts={"review", "plot_data", "scripts"}
    )
    fig_files = [f for f in fig_files if f.suffix.lower() in {".pdf", ".png", ".jpg", ".jpeg"}]

    tbl_root = root / "results" / "tables"
    tbl_files, rejected_tbls = _safe_walk_files(tbl_root, root)
    tbl_files = [p for p in tbl_files if p.suffix.lower() in {".csv", ".tsv"}]

    # Group figure assets by relative stem so both vector PDF and raster PNG are bundled without duplicate checks
    by_stem: dict[str, dict[str, Path]] = {}
    for fig in fig_files:
        rel_stem = fig.relative_to(fig_root).with_suffix("").as_posix()
        by_stem.setdefault(rel_stem, {})[fig.suffix.lower()] = fig

    with tempfile.TemporaryDirectory(dir=target.parent) as temp:
        base = Path(temp) / target.name
        base.mkdir()
        document = Document()
        inline_inserted: set[str] = set()
        img_line_re = re.compile(r"^!\[([^\]]*)\]\(([^)]+)\)\s*$")
        rendered_md = refs.render(md, lib, style)

        for paragraph in paper.paragraphs(rendered_md):
            m_img = img_line_re.match(paragraph.strip())
            if m_img:
                img_stem = Path(m_img.group(2).split("?")[0]).stem
                matched_key = next((k for k in by_stem if Path(k).name == img_stem), None)
                if matched_key:
                    exts = by_stem[matched_key]
                    raster = exts.get(".png") or exts.get(".jpg") or exts.get(".jpeg")
                    if raster is not None:
                        document.add_picture(str(raster), width=Inches(6))
                        inline_inserted.add(matched_key)
                if m_img.group(1).strip():
                    document.add_paragraph(m_img.group(1).strip())
                continue
            if paragraph.startswith("#"):
                level = min(9, len(paragraph) - len(paragraph.lstrip("#")))
                document.add_heading(paragraph.lstrip("# "), level)
            else:
                document.add_paragraph(paragraph)

        source_rows: list[tuple[str, str, Path]] = []
        problems: list[str] = [*rejected_figs, *rejected_tbls]
        check_errors: list[str] = []
        graphics: list[str] = []

        for rel_stem, exts in sorted(by_stem.items()):
            for ext, fig in sorted(exts.items()):
                asset = Path("figures") / fig.relative_to(fig_root)
                (base / asset).parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(fig, base / asset)

            tex_fig = exts.get(".pdf") or exts.get(".png") or exts.get(".jpg") or exts.get(".jpeg")
            if tex_fig is not None:
                tex_asset = Path("figures") / tex_fig.relative_to(fig_root)
                graphics.append(_safe_tex_asset(tex_asset))

            raster = exts.get(".png") or exts.get(".jpg") or exts.get(".jpeg")
            if raster is not None and rel_stem not in inline_inserted:
                document.add_picture(str(raster), width=Inches(6))

            rep_fig = exts.get(".png") or tex_fig
            assert rep_fig is not None
            rep_asset = Path("figures") / rep_fig.relative_to(fig_root)
            check = rep_fig.with_suffix(".check.json")
            if not check.is_file() or check.is_symlink():
                check_errors.append(rep_asset.as_posix())
            else:
                try:
                    if not json.loads(check.read_text(encoding="utf-8")).get("ok"):
                        check_errors.append(rep_asset.as_posix())
                except Exception:  # noqa: BLE001
                    check_errors.append(rep_asset.as_posix())

            trace = provenance.trace(root, rep_fig)
            sources = {
                c["path"]: c
                for c in _sources(trace)
                if "plot_data" in Path(c["path"]).parts and c["path"].endswith(".csv")
            }
            if not sources or trace.get("note"):
                problems.append(rep_asset.as_posix())
            for rel, node in sources.items():
                cand = root / rel
                if cand.is_symlink():
                    problems.append(rel)
                    continue
                path = cand.resolve()
                if not path.is_relative_to(root) or not path.is_file() or node.get("note") or not node.get("recorded"):
                    problems.append(rel)
                else:
                    source_rows.append((rep_fig.stem, rel, path))

        document.save(base / "manuscript.docx")

        lines = [r"\documentclass{article}", r"\usepackage{graphicx}", r"\begin{document}"]
        for line in refs.body_and_refs(md)[0].splitlines():
            if img_line_re.match(line.strip()):
                continue
            h = re.match(r"^(#+)\s+(.*)", line)
            lines.append((r"\section*{" + _latex(h[2]) + "}") if h else _latex(line))
        lines.extend([*graphics, r"\bibliographystyle{plain}", r"\bibliography{references}", r"\end{document}"])
        (base / "manuscript.tex").write_text("\n".join(lines) + "\n", encoding="utf-8")
        cited_keys = set(refs.order(md))
        (base / "references.bib").write_text(
            refs.to_bibtex([e for e in lib if e["key"] in cited_keys]),
            encoding="utf-8",
        )

        _tables(base, "Source_Data", source_rows)
        _tables(
            base,
            "Supplementary_Tables",
            [(p.stem, p.relative_to(root).as_posix(), p) for p in tbl_files],
        )

        responses = ["| Quote | Comment | Action | Version changes |", "|---|---|---|---|"]
        for c in paper.comments(root):
            if c["status"] in {"done", "wontfix"}:
                a, b = c["v"], c.get("resolved_in", c["v"])
                diff = paper.diff(root, a, b) if a != b else []
                cells = [
                    c.get("quote", ""),
                    c["text"],
                    c["status"] + (" " + c["reply"] if c.get("reply") else ""),
                    f"v{a} → v{b}" + (" " + " ".join(diff) if diff else ""),
                ]
                responses.append(
                    "| " + " | ".join(str(x).replace("|", r"\|").replace("\n", " ") for x in cells) + " |"
                )
        if len(responses) > 2:
            (base / "Revision_Response.md").write_text("\n".join(responses) + "\n", encoding="utf-8")

        def _errs(results: dict) -> list[str]:
            return [str(x) for k, v in results.items() if k != "warnings" for x in v]

        checks = {
            "gate": gate.open_blocks(root) if gate.load_all(root) else ["no recorded gate"],
            "report": _errs(report.check_all(root)) if (root / "report" / "report.md").is_file() else ["missing report"],
            "refs": _errs(refs.check(root, md)),
            "paper": _errs(paper.check(root)),
            "figure check.json": check_errors if graphics else ["no figures"],
            "provenance": problems if (graphics or rejected_figs or rejected_tbls) else ["no figure traces"],
        }
        (base / "submission_checklist.md").write_text(
            "\n".join(
                f"- {k}: " + ("FAIL — " + ", ".join(v) if v else "PASS")
                for k, v in checks.items()
            )
            + "\n",
            encoding="utf-8",
        )

        previous = Path(temp) / "previous"
        if target.exists():
            target.rename(previous)
        try:
            base.rename(target)
        except OSError:
            if previous.exists():
                previous.rename(target)
            raise
        if zip_output:
            archive = shutil.make_archive(str(Path(temp) / "archive"), "zip", target)
            Path(archive).replace(target.with_suffix(".zip"))
    return target
