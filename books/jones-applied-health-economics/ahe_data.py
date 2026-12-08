"""Load the data of Jones, Rice, Bago d'Uva and Balia, *Applied Health
Economics*, 2nd edition (Routledge, 2012).

The Health, Econometrics and Data Group (HEDG) at the University of York
publishes the book's Stata do-files and the subsets of the British Household
Panel Survey (BHPS) and the Health and Lifestyle Survey (HALS) that the book
uses, at https://www.york.ac.uk/economics/hedg/software/. This module
downloads the data once into ``~/.cache/ahe-data`` (override with
``AHE_CACHE``). The do-files are in ``original/``.

``read("ch2")`` reads ``AHE_2ed_Ch_2.dta`` as a pandas DataFrame (Stata
value labels not applied; ``read(name, labels=True)`` applies them). The
data sets by chapter:

- ``ch2``: BHPS panel; Chapters 2, 9 and 10;
- ``ch3``: health care costs; Chapters 3 and 12;
- ``ch5``: HALS, health and lifestyles; ``ch6``: HALS, smoking and mortality;
- ``ch7``: BHPS, health and retirement; ``ch8``: BHPS, health and wages.

Chapter 4 (SHARE vignettes, ``AHE_2ed_Ch_4a/b/c.dta``) and Chapter 11
(European Community Household Panel, Portugal, ``AHE_2ed_Ch_11.dta``) use
data that are not published with the code: SHARE and the ECHP are released
only to registered users.

``python ahe_data.py`` downloads everything and lists the data sets.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import pandas as pd

BASE = "https://www.york.ac.uk/media/economics/documents/herc/2012/"
CACHE = Path(os.environ.get("AHE_CACHE") or Path.home() / ".cache" / "ahe-data")

DATASETS = {f"ch{n}": f"AHE_2ed_Ch_{n}.dta" for n in (2, 3, 5, 6, 7, 8)}


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=600) as r:
                return r.read()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def names() -> list[str]:
    return list(DATASETS)


def path(name: str) -> Path:
    key = name.lower().removesuffix(".dta").removeprefix("ahe_2ed_").replace("_", "")
    if key not in DATASETS:
        raise KeyError(f"{name}: not one of {names()}")
    p = CACHE / DATASETS[key]
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(BASE + DATASETS[key]))
    return p


def fetch_all() -> None:
    """Download every data set (once)."""
    for n in DATASETS:
        path(n)


def read(name: str, labels: bool = False) -> pd.DataFrame:
    """A data set as a DataFrame; value labels applied only if ``labels``."""
    return pd.read_stata(path(name), convert_categoricals=labels)


if __name__ == "__main__":
    fetch_all()
    for n in names():
        print(f"{n:5s} {read(n).shape}")
    print(f"data in {CACHE}")
