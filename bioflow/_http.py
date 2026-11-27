"""Small HTTP helper for NCBI E-utilities with polite rate limiting."""
from __future__ import annotations

import os
import time

import requests

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
_LAST = [0.0]


def eutils(endpoint: str, **params) -> dict:
    """Call an E-utilities endpoint and return parsed JSON.

    Respects NCBI's limit (3 req/s, 10 with NCBI_API_KEY).
    """
    key = os.environ.get("NCBI_API_KEY")
    if key:
        params["api_key"] = key
    gap = 0.11 if key else 0.35
    wait = gap - (time.time() - _LAST[0])
    if wait > 0:
        time.sleep(wait)
    params.setdefault("retmode", "json")
    params.setdefault("tool", "bioflow")
    for attempt in range(3):
        r = requests.get(f"{EUTILS}/{endpoint}.fcgi", params=params, timeout=30)
        _LAST[0] = time.time()
        if r.status_code == 429:
            time.sleep(1 + attempt)
            continue
        r.raise_for_status()
        return r.json()
    r.raise_for_status()
    return {}
