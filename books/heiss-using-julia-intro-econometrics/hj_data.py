"""Data for Heiss and Brunner, *Using Julia for Introductory Econometrics* (2023).

The book's Julia scripts load Wooldridge's data sets with the Julia package
WooldridgeDatasets (``wooldridge("wage1")``). The same data sets come with
the Python package ``wooldridge`` (both are ports of the R package
wooldridge), so ``read("wage1")`` takes them from there, with no download.

Three files the scripts expect on disk are downloaded once into
``~/.cache/heiss-julia-data`` (override with ``HEISS_JULIA_CACHE``):

- ``sales`` and ``sales_txt`` (Chapter 1, ``data/sales.csv`` and
  ``data/sales.txt``) from the book's site, https://urfie.net/code.html ;
- ``CPS1985`` (Chapter 7, ``data/CPS1985.csv``), R's ``AER::CPS1985``, from
  the Rdatasets archive at a fixed commit, the same file as the Python
  edition of the book uses.

    from hj_data import read, names
    df = read("wage1")
    names()                    # the 40 data sets the scripts read

``path(name)`` returns a CSV copy of a data set in the cache (written on
first use), for programs other than Python. ``python hj_data.py`` writes
them all, and a ``.dta`` copy of each (numeric columns as doubles) for the
Stata reference runs in ``stata/``, and lists the data sets.

Simulations write their random draws to ``<cache>/sim`` with
``save_draws`` while a chapter script runs; the do-files read them.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
import wooldridge as woo

CACHE = Path(os.environ.get("HEISS_JULIA_CACHE") or Path.home() / ".cache" / "heiss-julia-data")

RDATASETS = ("https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/"
             "1dcc2bf5f955cc1224a3e1307256e1fe86b68dae/csv/")
EXTERNAL = {
    "sales": "https://urfie.net/downloads/sales.csv",
    "sales_txt": "https://urfie.net/downloads/sales.txt",
    "CPS1985": RDATASETS + "AER/CPS1985.csv",
}

# Every wooldridge("...") call in the book's Julia scripts (danielbr2/U.FIE, Julia/)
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


def names() -> list[str]:
    return WOOLDRIDGE + list(EXTERNAL)


def _external(name: str) -> Path:
    p = CACHE / "downloads" / EXTERNAL[name].rsplit("/", 1)[-1]
    if not p.exists():
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(EXTERNAL[name]))
    return p


def read(name: str) -> pd.DataFrame:
    """The data set ``name`` as the book's scripts load it."""
    if name == "sales":      # no header row; the script supplies the names
        return pd.read_csv(_external(name), header=None,
                           names=["year", "product1", "product2", "product3"])
    if name == "sales_txt":
        return pd.read_csv(_external(name), sep=" ")
    if name in EXTERNAL:
        return pd.read_csv(_external(name)).drop(columns=["rownames"], errors="ignore")
    if name not in WOOLDRIDGE:
        raise KeyError(f"{name!r}: not a data set of the book")
    return woo.dataWoo(name).copy()


data = read   # the name hp_data.py uses


def path(name: str) -> Path:
    """A CSV copy of data set ``name`` in the cache, written on first use."""
    p = CACHE / f"{name}.csv"
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        read(name).to_csv(p, index=False, float_format="%.17g")
    return p


def save_draws(name: str, *arrays) -> None:
    """Write random draws for the Stata run: raw little-endian float64, C order.

    Several arrays are written one after the other into ``<cache>/sim/<name>.bin``.
    """
    sim = CACHE / "sim"
    sim.mkdir(parents=True, exist_ok=True)
    with open(sim / f"{name}.bin", "wb") as fh:
        for a in arrays:
            np.ascontiguousarray(a, dtype="<f8").tofile(fh)


def to_stata(name: str) -> Path:
    """A ``.dta`` copy of data set ``name`` in the cache, numeric columns as doubles."""
    df = read(name)
    for c in df.columns:
        if pd.api.types.is_bool_dtype(df[c]) or pd.api.types.is_numeric_dtype(df[c]):
            df[c] = df[c].astype("float64")
    p = CACHE / f"{name}.dta"
    CACHE.mkdir(parents=True, exist_ok=True)
    df.to_stata(p, write_index=False, version=118)
    return p


def fetch_all() -> None:
    for name in names():
        path(name)
        to_stata(name)


if __name__ == "__main__":
    fetch_all()
    for name in names():
        d = read(name)
        print(f"{name:10s} {d.shape[0]:6d} x {d.shape[1]:3d}")
    print(f"data in {CACHE}")
