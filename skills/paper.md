---
name: paper-writer
description: Draft a manuscript from a finished topic, then revise it from the user's comments in the notebook. Use when the user asks to write the paper, or says "按批注改论文 <topic>".
---

# Paper writer

The paper lives in `<topic>/paper/` (`bioflow/paper.py`): every version in `versions/vNNN.md`,
the user's comments in `comments.json`, history in `paper.json`. Never edit a version file in
place and never delete one; each revision is a new version.

## First draft

1. The topic's analysis is done and `report/report.md` exists (`python -m bioflow report draft <topic>`).
2. `python -m bioflow report paper draft <topic>` writes v001 from the report: Abstract, Introduction,
   Results, Discussion (candidate targets, limitations), Methods, Data availability, Figure legends,
   References. Prose the data cannot write is marked `<!-- AGENT: ... -->`.
3. Copy the current version (`python -m bioflow report paper path <topic>`) to a scratch file, fill every
   AGENT item following `skills/report.md` (numbers only from `results/tables/`, verified citations,
   unverified ones marked UNVERIFIED, plain style), then
   `python -m bioflow report paper save <topic> <file> --note "filled AGENT items"`.
4. `python -m bioflow report paper check <topic>` and fix every number, direction and unit hit.

## Revising from comments ("按批注改论文")

1. `python -m bioflow status edits <topic>` (what else the user changed), then
   `python -m bioflow report paper comments <topic>`: each open comment, the text it quotes and the
   paragraph it sits on now.
2. Copy the current version to a scratch file and change only what the comments ask, plus what
   the change forces elsewhere (a renamed term, the abstract when a result sentence changes).
   Keep the rest word for word so the version diff shows exactly what the comments caused.
3. A comment that would break a hard rule (invent a number or citation, claim a condition effect
   from cell-level P values, overstate a result) is not followed: close it as `--wontfix` and say
   why in the reply. A comment you cannot settle from the files stays open with a reply asking
   the user.
4. Save once, closing what you addressed and answering every comment in one short sentence
   (what changed, where):

       python -m bioflow report paper save <topic> <file> --done c1,c2 --wontfix c4 \
           --reply c1="摘要第二句改为被动语态" --reply c4="不改：该数字来自 de_Neutrophil.csv" \
           --note "按 4 条批注修改"

5. `python -m bioflow report paper check <topic>`; if it finds problems, fix and save again.
6. Tell the user the new version number, which comments were done or not followed and why.
   The notebook page shows the new version, the replies and a "对比上一版" diff by itself.

## Citations ("核对引用")

References live in the big project's library `literature/library.json` (`bioflow/refs.py`), shared by
its sub-topics. The text cites with keys, `[@wolock2019scrublet]` or `[@a; @b]`; never number by hand
and never write a reference from memory: the page and the export number them in order of first use
and build the References section from the library.

1. Add a paper only by an id that resolves: `python -m bioflow report refs add <topic> <PMID|DOI> …` fetches it
   from PubMed or Crossref (stored as `verified`). An id that does not resolve is refused.
   Intake papers and method-card sources come in by themselves (`paper draft`, or `refs import`);
   `.bib`/`.ris` from Zotero: `refs import <topic> file.ris`. Imported entries are `unchecked` until
   `python -m bioflow report refs verify <topic> --unchecked`.
2. Cite: `python -m bioflow report paper cite <topic> <key|PMID|DOI> … --after "<words of the sentence>"`
   (a new version), or edit the copy and save. PMIDs/DOIs typed in the text: `refs normalize <topic>`.
3. Check: `python -m bioflow report refs check <topic>` (also in `paper check` as `cite_*`). Every list must end
   empty except `needs_judgement` while you work through it.
4. Support: `python -m bioflow report refs support <topic>` lists each citing sentence with the paper's title and
   abstract. Read them and record one verdict per sentence:
   `python -m bioflow report refs judge <topic> <key> "<words of the sentence>" supports|partial|no --note "…"`.
   The word-overlap number is a hint only. For `partial` or `no`, change the sentence or the citation
   (find a better paper with the literature plugins first, then `refs add`), and save a new version.
   A claim with no supporting paper loses the citation or is softened; it never keeps a wrong one.
5. Tell the user how many citations were checked, which were changed and why.

The page shows the numbered list with 已核实 / 未核实 / 信息不符 / 查无此文 and the support verdicts; the
user can select a sentence and press “＋ 引用” to cite by key, PMID or DOI.

BibTeX/RIS: `python -m bioflow report refs export <topic> --cited --to bib` (`paper/references.bib`, cited
papers in order) or the whole library with no `--cited`. Zotero imports both. Zotero web API sync is
optional: set `ZOTERO_API_KEY` and `ZOTERO_LIBRARY=users/<id>` (or `groups/<id>`), then
`refs zotero push|pull <topic> [--collection KEY]`; pulled items are `unchecked` until `refs verify`.

## Export

`python -m bioflow report paper export <topic> --to docx` (pandoc; AGENT markers are dropped, figures
embedded, `[@key]` citations numbered and the reference list written from the library). The file is written next to the version, e.g. `paper/versions/v003.docx`.

## Taste & blind audit

Before submission, run `python -m bioflow report paper taste <topic> --save` (optionally adding orthogonal
1–5 `--score dim=val` entries across `problem_significance`, `mechanistic_rigor`,
`generality_robustness`, `narrative_visual_impact`) to strip hype phrases, produce a de-jargoned
blind abstract, verify coverage of the four journal acceptance criteria (`new_avenue`,
`critical_problem`, `impactful_method`, `interest`), and check against same-cohort observational
evidence double-counting.

The likelihood ratios shipped in `bioflow/taste.py` are placeholders, not fitted to accept/reject
outcomes, so without `--lr-table` the score is marked UNCALIBRATED and only gives a log-LR sum for
ranking drafts against each other. Never report it as an acceptance probability. A probability
appears only with `--lr-table <json> --prior <base rate>`, where the table comes from
`taste.fit_lr_table()` on labelled records and was checked with `taste.evaluate_calibration()`.
