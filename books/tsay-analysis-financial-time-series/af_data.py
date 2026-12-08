"""Load the data of Tsay, *Analysis of Financial Time Series*, 3rd ed. (Wiley 2010).

Tsay publishes every data file of the book, one text file each, on the book's
page at Chicago Booth
(https://faculty.chicagobooth.edu/ruey-s-tsay/research/analysis-of-financial-time-series-3rd-edition).
This module downloads the files the chapter scripts use, once, into
``~/.cache/afts-data`` (override with ``AFTS_CACHE``).

``read("m-intc7308")`` returns a DataFrame. Files with a header line keep
their column names (lower case; names that start with a digit get a letter in
front); files without one get the names listed in ``FILES``. A lone ``.``
is a missing value (two months of IBM in ``m-ibmvwew2697.txt``).

The do-files read the same data as CSV: ``python af_data.py`` downloads every
file and writes ``<cache>/csv/<name>.csv`` (17 significant digits, so Stata
reads exactly the numbers Python reads). Run it once before the do-files.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import pandas as pd

BASE = "https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/fts3/"
CACHE = Path(os.environ.get("AFTS_CACHE") or Path.home() / ".cache" / "afts-data")
RAW = CACHE / "raw"
CSV = CACHE / "csv"

# name -> (file name, column names if the file has no header, else None)
FILES = {
    # Chapter 1
    "d-ibm3dx7008": ("d-ibm3dx7008.txt", None),
    "d-intc7208": ("d-intc7208.txt", None),
    "d-3m7008": ("d-3m7008.txt", None),
    "d-msft8608": ("d-msft8608.txt", None),
    "d-c8608": ("d-c8608.txt", None),
    "m-ibm3dx2608": ("m-ibm3dx2608.txt", None),
    "m-intc7308": ("m-intc7308.txt", None),
    "m-3m4608": ("m-3m4608.txt", None),
    "m-msft8608": ("m-msft8608.txt", None),
    "m-c8608": ("m-c8608.txt", None),
    # Chapter 2
    "dgnp82": ("dgnp82.txt", ["gnp"]),
    "q-gdp4708": ("q-gdp4708.txt", None),
    "d-sp55008": ("d-sp55008.txt", None),
    "q-jnj": ("q-jnj.txt", ["earn"]),
    "m-deciles08": ("m-deciles08.txt", None),
    "w-gs1yr": ("w-gs1yr.txt", None),
    "w-gs3yr": ("w-gs3yr.txt", None),
    # Chapter 3
    "sp500": ("sp500.dat", ["sp"]),
    "m-ibmvwew2697": ("m-ibmvwew2697.txt", None),
    "m-ibmvwewsp2603": ("m-ibmvwewsp2603.txt", None),
    # Chapter 4
    "q-gnp4791": ("q-gnp4791.txt", ["gnp"]),
    # Chapter 6
    "d-ibmy98": ("d-ibmy98.txt", ["date", "rtn"]),
    # Chapter 7
    "d-ibm6298": ("d-ibm6298.txt", None),
    "d-ibmln98wm": ("d-ibmln98wm.txt", ["t", "r"]),
    "d-ibml25x": ("d-ibml25x.txt", ["x1", "x2", "x3", "x4", "x5"]),
    # Chapter 8
    "m-ibmsp2608": ("m-ibmsp2608.txt", None),
    "m-gs1n3-5301": ("m-gs1n3-5301.txt", ["gs1", "gs3", "date"]),
    "w-tb3n6ms": ("w-tb3n6ms.txt", None),
    "sp5may": ("sp5may.dat", None),
    "d-bhp0206": ("d-bhp0206.txt", None),
    "d-vale0206": ("d-vale0206.txt", None),
    # Chapter 9
    "m-fac9003": ("m-fac9003.txt", None),
    "m-5clog-9008": ("m-5clog-9008.txt", None),
    "m-bnd": ("m-bnd.txt", None),
    # Chapter 11
    "aa-3rv": ("aa-3rv.txt", ["rv5", "rv10", "rv20"]),
}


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


def path(name: str) -> Path:
    """The cached file of ``name``, downloaded on first use."""
    fname = FILES[name][0]
    p = RAW / fname
    if not p.exists():
        RAW.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(BASE + fname))
    return p


def _clean(c: str) -> str:
    c = c.strip().lower()
    return f"v{c}" if c[:1].isdigit() else c


def read(name: str) -> pd.DataFrame:
    """The data file ``name`` (see ``FILES``) as a DataFrame."""
    names = FILES[name][1]
    p = path(name)
    if names is None:
        d = pd.read_csv(p, sep=r"\s+", engine="python", na_values=".")
        d.columns = [_clean(c) for c in d.columns]
    else:
        d = pd.read_csv(p, sep=r"\s+", engine="python", header=None, names=names, na_values=".")
    return d


def write_csv() -> None:
    """Every file as ``<cache>/csv/<name>.csv`` for the do-files."""
    CSV.mkdir(parents=True, exist_ok=True)
    for name in FILES:
        read(name).to_csv(CSV / f"{name}.csv", index=False, float_format="%.17g")


if __name__ == "__main__":
    write_csv()
    print(f"{len(FILES)} files in {RAW}; CSV copies in {CSV}")
