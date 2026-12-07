"""Load the data of Daníelsson, *Financial Risk Forecasting* (Wiley, 2011).

The book's code (https://www.financialriskforecasting.com/book-code/) reads
two files, both published on the same site:

- ``index.csv``: a simulated stock index, one column ``Index`` (prices);
- ``stocks.csv``: prices of three simulated stocks, columns ``A``, ``B``, ``C``.

The site serves the current versions of the files (last changed May 2023,
when the code was updated); there is no versioned copy. This module
downloads them once into ``~/.cache/frf-data`` (override with ``FRF_CACHE``).

``read("index")`` returns the prices as a pandas DataFrame, the way R's
``read.csv('index.csv')`` reads them. The listings then take log returns,
``y = diff(log(price$Index))``.

    python frf_data.py        # download both files once and list them
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import pandas as pd

BASE = "https://www.financialriskforecasting.com/code/"
FILES = {"index": "index.csv", "stocks": "stocks.csv"}
CACHE = Path(os.environ.get("FRF_CACHE", Path.home() / ".cache" / "frf-data"))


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
    """The data sets: ``index`` and ``stocks``."""
    return list(FILES)


def path(name: str) -> Path:
    """The cached CSV file of one data set, downloaded first if needed."""
    p = CACHE / FILES[name]
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        tmp = p.with_suffix(".part")
        tmp.write_bytes(_download(BASE + FILES[name]))
        tmp.replace(p)
    return p


def fetch_all() -> None:
    """Download both files (once)."""
    for name in FILES:
        path(name)


def read(name: str) -> pd.DataFrame:
    """One data set as a pandas DataFrame of prices (float64)."""
    return pd.read_csv(path(name)).astype("float64")


if __name__ == "__main__":
    fetch_all()
    for n in names():
        d = read(n)
        print(f"{n:8s} {d.shape[0]:6d} x {d.shape[1]}  {list(d.columns)}")
    print(f"{len(names())} data sets in {CACHE}")
