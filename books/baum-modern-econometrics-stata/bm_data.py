"""Load the data of Baum, *An Introduction to Modern Econometrics Using Stata* (2e).

Stata Press publishes the book's data sets and do-files at
https://www.stata-press.com/data/imeus2/ (``net from`` the same address).
The do-files also read a few of Stata's example data sets with ``webuse``
and ``sysuse``. This module downloads both kinds once into
``~/.cache/imeus2`` (override with ``IMEUS2_CACHE``); ``python bm_data.py``
downloads all of them. The Stata reference runs in ``stata/`` read the same
cache, so both programs use the same files.

``read("traffic")`` returns a book data set and ``webuse("nlsw88")`` one of
Stata's, as ``pd.read_stata`` reads them without value labels, with every
numeric column as ``float64`` (Stata evaluates expressions in double
precision). ``labels("nlsw88", "industry")`` gives a variable's value labels.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

BOOK = "https://www.stata-press.com/data/imeus2/"
STATA = "https://www.stata-press.com/data/r18/"
CACHE = Path(os.environ.get("IMEUS2_CACHE") or Path.home() / ".cache" / "imeus2")

BOOK_FILES = [
    "4klem_wide_defl.dta", "abdata.dta", "bpress.dta", "census2a.dta", "census2b.dta",
    "census2c.dta", "census2d.dta", "child.dta", "cigconsump.dta", "election2024.dta",
    "expdata.dta", "fertil2.dta", "gdp4cty.dta", "griliches.dta", "grunfeldgaps.dta",
    "hmda.dta", "hprice2a.dta", "laborsub.dta", "mathpnl_long.dta", "mathpnl_wide.dta",
    "medinc.dta", "meps2003_er.dta", "nedata.dta", "panel84extract.dta", "parent.dta",
    "phillips.dta", "pop2020_2023.dta", "pubschl.dta", "pulse_week52.dta",
    "reshapestate.dta", "traffic.dta", "ukrates.dta", "votes20.dta", "womenwk.dta",
    "appa_1.txt", "appa_2.txt", "appa_3.txt", "appa_4.txt", "cpr2024.xlsx",
    "09289-0001-data.dct", "09289-0001-data.txt", "09289-infix.dct",
]
STATA_FILES = ["nlsw88", "grunfeld", "turksales", "usmacro", "nlswork", "lutkepohl", "401k",
               "urates", "lifeexp"]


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


def fetch(filename: str, base: str = BOOK, sub: str = "") -> Path:
    """Path of a file in the cache, downloading it once."""
    path = CACHE / sub / filename
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(path.suffix + ".part")
        tmp.write_bytes(_download(base + filename))
        tmp.replace(path)
    return path


def _float(df: pd.DataFrame) -> pd.DataFrame:
    for col in df.columns:
        if pd.api.types.is_numeric_dtype(df[col]) and not pd.api.types.is_bool_dtype(df[col]) \
                and df[col].dtype != np.float64:
            df[col] = df[col].astype(float)
    return df


def _read_dta(path: Path) -> pd.DataFrame:
    return _float(pd.read_stata(path, convert_categoricals=False, convert_dates=False))


def read(name: str) -> pd.DataFrame:
    """A data set of the book, ``use name``."""
    return _read_dta(fetch(name if name.endswith(".dta") else name + ".dta"))


def webuse(name: str) -> pd.DataFrame:
    """One of Stata's example data sets, ``webuse name`` / ``sysuse name``."""
    return _read_dta(fetch(name + ".dta", STATA, "webuse"))


def labels(name: str, variable: str, stata: bool = True) -> dict:
    """The value labels of ``variable`` in a data set (``stata``: a webuse one)."""
    path = fetch(name + ".dta", STATA, "webuse") if stata else fetch(name + ".dta")
    with pd.io.stata.StataReader(path) as r:
        r.read(1)
        lab = r.value_labels()
        names, vl = list(r._varlist), list(r._lbllist)  # value-label name of each variable
    return lab.get(vl[names.index(variable)], {})


if __name__ == "__main__":
    for f in BOOK_FILES:
        fetch(f)
    for f in STATA_FILES:
        fetch(f + ".dta", STATA, "webuse")
    print(CACHE, len(BOOK_FILES) + len(STATA_FILES), "files")
