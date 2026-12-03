"""Load the data of Becketti, *Introduction to Time Series Using Stata* (rev. ed., 2020).

Stata Press publishes the book's data sets at
https://www.stata-press.com/data/itsus1r/ (``net get itsus1r_data``). This
module downloads them once into ``~/.cache/becketti-data`` (override with
``BECKETTI_CACHE``). Chapter 1 also uses Stata's ``auto.dta``
(``sysuse auto``), fetched from the Stata 18 manual data sets.

``read_data("quarterly")`` keeps Stata's dates as numbers (days, months or
quarters since 1960, as ``%td``, ``%tm`` and ``%tq`` store them) and returns
every numeric column as ``float64``, because Stata evaluates expressions in
double precision.

Simulated series: Stata and NumPy draw different random numbers, so the
chapter scripts make the draws with NumPy and write them to ``<cache>/sim/``;
the do-files read them there. Run a chapter script before its do-file.

Run ``python bk_data.py`` once before the do-files: they read the same cache.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

BASE = "https://www.stata-press.com/data/itsus1r/"
AUTO = "https://www.stata-press.com/data/r18/auto.dta"
FILES = ["conwages", "currcomp", "cycle", "daily", "monthly", "quarterly", "ted", "trend",
         "varexample", "wages", "wbdata", "weekly"]
CACHE = Path(os.environ.get("BECKETTI_CACHE", Path.home() / ".cache" / "becketti-data"))
SIM = CACHE / "sim"


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=300) as r:
                return r.read()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def fetch(name: str) -> Path:
    """Path of ``<name>.dta`` in the cache, downloading it once."""
    path = CACHE / f"{name}.dta"
    if not path.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        path.write_bytes(_download(AUTO if name == "auto" else f"{BASE}{name}.dta"))
    return path


def read_data(name: str) -> pd.DataFrame:
    with pd.io.stata.StataReader(fetch(name)) as r:
        d = r.read(convert_dates=False, convert_categoricals=False)
    for c in d.columns:
        if pd.api.types.is_numeric_dtype(d[c]):
            d[c] = d[c].astype("float64")
    return d


def labels(name: str) -> dict:
    """Value labels of a data set: {label name: {value: text}}."""
    with pd.io.stata.StataReader(fetch(name)) as r:
        return r.value_labels()


def sim_path(name: str) -> Path:
    SIM.mkdir(parents=True, exist_ok=True)
    return SIM / f"{name}.csv"


def tq(year: int, q: int) -> int:
    """Stata's tq(): quarters since 1960q1."""
    return 4 * (year - 1960) + q - 1


def tm(year: int, m: int) -> int:
    """Stata's tm(): months since 1960m1."""
    return 12 * (year - 1960) + m - 1


def mdy(m: int, d: int, y: int) -> int:
    """Stata's mdy(): days since 1 January 1960."""
    return int((pd.Timestamp(year=y, month=m, day=d) - pd.Timestamp("1960-01-01")).days)


def td_to_timestamp(x) -> pd.Series:
    return pd.Timestamp("1960-01-01") + pd.to_timedelta(np.asarray(x, float), unit="D")


if __name__ == "__main__":
    for f in FILES + ["auto"]:
        print(fetch(f))
