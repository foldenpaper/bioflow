# Reviewed extra benchmark cases

Each `<case>.py` here was proposed with `python -m bioflow learn propose-check` (usually after a review,
a run reflection or a user note found a flaw), previewed against the cards it targets, and accepted by
the user in the notebook (知识库 → 待审核). Accepting it also appended the case to those cards'
`benchmark:` list. `bioflow/bench_cases.py` loads every file here at import.

Cases are only ever added. Removing or loosening one needs a reviewed pull request.
