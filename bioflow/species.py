"""Guess human or mouse from gene symbols (HGNC upper case vs MGI title case), for cards whose package needs the
species (MCP-counter vs mMCP-counter, STRING taxon, ChEA3 human symbols)."""
from __future__ import annotations

import pandas as pd

TAXON = {"human": 9606, "mouse": 10090, "rat": 10116}


def guess_species(symbols) -> str:
    s = pd.Series([str(x) for x in symbols if str(x)[:1].isalpha()]).head(5000)
    if s.empty:
        return "human"
    mouse = s.str.match(r"^[A-Z][a-z0-9]+$").mean()
    human = s.str.match(r"^[A-Z][A-Z0-9]+$").mean()
    return "mouse" if mouse > human else "human"
