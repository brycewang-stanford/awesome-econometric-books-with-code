"""Data for Heiss and Brunner, *Using R for Introductory Econometrics* (2nd ed.).

The book loads Wooldridge's data sets with R's ``wooldridge`` package
(``data(wage1, package="wooldridge")``); ``data("wage1")`` reads the same data
from the Python ``wooldridge`` package. Chapter 7 also
reads ``CPS1985`` from R's AER package, which ``data("CPS1985")`` downloads
once from the Rdatasets archive (a fixed commit) into the cache.

The Stata reference runs read the very same frames:
``python hr_data.py`` writes every data set the book uses to
``~/.cache/heiss-r-data/<name>.dta`` (override with ``HEISSR_CACHE``), with
all numeric columns stored as doubles, so that both programs see identical
numbers. Simulations write their random draws to ``<cache>/sim`` with
``save_draws`` while the chapter script runs; the do-files read them.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
import wooldridge as woo

CACHE = Path(os.environ.get("HEISSR_CACHE") or Path.home() / ".cache" / "heiss-r-data")
SIM = CACHE / "sim"

RDATASETS = ("https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/"
             "1dcc2bf5f955cc1224a3e1307256e1fe86b68dae/csv/")
EXTERNAL = {"CPS1985": RDATASETS + "AER/CPS1985.csv"}

WOOLDRIDGE = [
    "401k", "401ksubs", "affairs", "attend", "audit", "barium", "bwght", "card",
    "ceosal1", "cps78_85", "crime1", "crime2", "crime4", "fertil3", "gpa1", "gpa2",
    "gpa3", "hprice1", "hprice2", "hseinv", "intdef", "inven", "jtrain", "kielmc",
    "lawsch85", "meap93", "mlb1", "mroz", "nyse", "phillips", "prminwge", "rdchem",
    "recid", "smoke", "vote1", "wage1", "wagepan",
]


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


def data(name: str) -> pd.DataFrame:
    """The data set ``name`` as the book loads it."""
    if name in EXTERNAL:
        path = CACHE / f"{name}.csv"
        if not path.exists():
            CACHE.mkdir(parents=True, exist_ok=True)
            path.write_bytes(_download(EXTERNAL[name]))
        df = pd.read_csv(path)
        return df.drop(columns=["rownames"], errors="ignore")
    return woo.dataWoo(name).copy()


def save_draws(name: str, *arrays) -> None:
    """Write random draws for the Stata run: raw little-endian float64, C order.

    Several arrays are written one after the other into ``<cache>/sim/<name>.bin``.
    """
    SIM.mkdir(parents=True, exist_ok=True)
    with open(SIM / f"{name}.bin", "wb") as fh:
        for a in arrays:
            np.ascontiguousarray(a, dtype="<f8").tofile(fh)


def to_stata(name: str) -> Path:
    df = data(name)
    for c in df.columns:
        if pd.api.types.is_bool_dtype(df[c]) or pd.api.types.is_numeric_dtype(df[c]):
            df[c] = df[c].astype("float64")
    path = CACHE / f"{name}.dta"
    df.to_stata(path, write_index=False, version=118)
    return path


if __name__ == "__main__":
    CACHE.mkdir(parents=True, exist_ok=True)
    for name in WOOLDRIDGE + list(EXTERNAL):
        print(to_stata(name))
