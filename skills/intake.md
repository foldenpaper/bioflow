---
name: topic-intake
description: Turn a research topic into a literature summary, a list of public datasets and an analysis plan for user approval. Use at the start of every new topic.
---

# Topic intake

## When
The user names a research topic ("explore hepatic IR injury", "macrophages in MASH")
rather than a single file. This is always step 1.

## Steps

1. **Translate the topic into an English search query.** Use MeSH-style terms and
   synonyms joined with OR, e.g.
   `("ischemia reperfusion" OR "ischemia-reperfusion") AND (liver OR hepatic)`.
   Show the query to the user in your reply.
2. **Run intake:**
   ```bash
   python -m bioflow intake "<topic>" --query '<query>' --require <organ terms, e.g. liver hepat>
   ```
   This creates `projects/<slug>/` with `literature/papers.json`,
   `data/datasets.csv` and a drafted `plan.md`.
3. **Read the literature.** For the top reviews and recent studies, read abstracts and,
   where possible, full text. Use literature plugins first (PubMed, bioRxiv, Consensus MCP
   or Antigravity extensions); add any important paper they find that intake missed to
   `papers.json` with `found_by`. Fall back to `python -m bioflow pubmed` without plugins. Fill section 1 of the plan.
   Every mechanism bullet carries a PMID that is in `papers.json`.
4. **Screen datasets.** Open each candidate GEO page or its summary and keep only those with:
   the right model or tissue, at least 2 biological replicates per group where a
   condition comparison is planned, and downloadable counts (or raw reads if the user
   accepts realignment). Fill "Selected datasets" and "Exclusion notes".
5. **Draft the route.** For each step pick a card with
   `python -m bioflow methods --modality <m> --slot <slot>`. If no card fits,
   say so and propose one (see `skills/learn.md`). Fill sections 4 and 5.
6. **Stop.** Send the user the plan with a 5 line summary and ask for approval.
   Do not download data or run analysis before approval.

## Quality bar
- No invented accessions or PMIDs: everything comes from the generated files or a live lookup.
- State the statistical unit (animal, donor, sample) for each comparison.
- Prefer the same species across datasets; flag cross-species steps explicitly.
