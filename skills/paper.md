---
name: paper-writer
description: Draft a manuscript from a finished topic, then revise it from the user's comments in the notebook. Use when the user asks to write the paper, or says "按批注改论文 <topic>".
---

# Paper writer

The paper lives in `<topic>/paper/` (`bioflow/paper.py`): every version in `versions/vNNN.md`,
the user's comments in `comments.json`, history in `paper.json`. Never edit a version file in
place and never delete one; each revision is a new version.

## First draft

1. The topic's analysis is done and `report/report.md` exists (`python -m bioflow draft <topic>`).
2. `python -m bioflow paper draft <topic>` writes v001 from the report: Abstract, Introduction,
   Results, Discussion (candidate targets, limitations), Methods, Data availability, Figure legends,
   References. Prose the data cannot write is marked `<!-- AGENT: ... -->`.
3. Copy the current version (`python -m bioflow paper path <topic>`) to a scratch file, fill every
   AGENT item following `skills/report.md` (numbers only from `results/tables/`, verified citations,
   unverified ones marked UNVERIFIED, plain style), then
   `python -m bioflow paper save <topic> <file> --note "filled AGENT items"`.
4. `python -m bioflow paper check <topic>` and fix every number, direction and unit hit.

## Revising from comments ("按批注改论文")

1. `python -m bioflow edits <topic>` (what else the user changed), then
   `python -m bioflow paper comments <topic>`: each open comment, the text it quotes and the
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

       python -m bioflow paper save <topic> <file> --done c1,c2 --wontfix c4 \
           --reply c1="摘要第二句改为被动语态" --reply c4="不改：该数字来自 de_Neutrophil.csv" \
           --note "按 4 条批注修改"

5. `python -m bioflow paper check <topic>`; if it finds problems, fix and save again.
6. Tell the user the new version number, which comments were done or not followed and why.
   The notebook page shows the new version, the replies and a "对比上一版" diff by itself.

## Export

`python -m bioflow paper export <topic> --to docx` (pandoc; AGENT markers are dropped, figures
embedded). The file is written next to the version, e.g. `paper/versions/v003.docx`.
