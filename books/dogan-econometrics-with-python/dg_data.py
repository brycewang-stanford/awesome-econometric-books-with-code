"""Load the data of Doğan and Taşpınar, *Introduction to Econometrics with Python*.

The authors publish every dataset of the book in
https://github.com/osmdogan/datasets. This module downloads a file once, at a
fixed commit of that repository, into ``~/.cache/dogan-data`` (override with
``DOGAN_CACHE``). ``python dg_data.py`` downloads all of them; run it once
before the Stata do-files, which read the same cache.

``read("caschool.csv")`` returns the file as the book reads it
(``pd.read_csv`` / ``pd.read_excel`` / ``pd.read_stata``), with every
numeric column as ``float64`` (Stata evaluates expressions in double
precision). Pass keyword arguments through, for example ``sheet_name``.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

COMMIT = "e4c49a898a62e6106d3b5cea6292778779051046"
URL = f"https://raw.githubusercontent.com/osmdogan/datasets/{COMMIT}/"
CACHE = Path(os.environ.get("DOGAN_CACHE") or Path.home() / ".cache" / "dogan-data")

FILES = [
    "CK1994.dta", "CPS96_15.xlsx", "DS2004.dta", "FRED-QD.dta", "FrozenJuice.csv",
    "GrowthRate.xlsx", "LM2007.dta", "STAR.csv", "TermSpread.csv", "WILL500IND.csv",
    "ca_school_testscore_insample.dta", "ca_school_testscore_outofsample.dta",
    "caschool.csv", "caschool.xlsx", "ch8_cps.xlsx", "cig_ch12.xlsx", "fatality.csv",
    "hmda.csv", "macroseries.csv", "maketable1.dta", "maketable2.dta", "maketable4.dta",
    "mcas.xlsx", "state_income.csv", "tsdata.xlsx", "us_macro_quarterly.xlsx",
] + [f"expnd_{y}.csv" for y in range(1993, 2016)]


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


def fetch(filename: str) -> Path:
    """Path of a data file in the cache, downloading it once."""
    path = CACHE / filename
    if not path.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(path.suffix + ".part")
        tmp.write_bytes(_download(URL + filename))
        tmp.replace(path)
    return path


def _float(df: pd.DataFrame) -> pd.DataFrame:
    for col in df.columns:
        if pd.api.types.is_numeric_dtype(df[col]) and not pd.api.types.is_bool_dtype(df[col]) \
                and df[col].dtype != np.float64:
            df[col] = df[col].astype(float)
    return df


def read(filename: str, **kwargs) -> pd.DataFrame:
    path = fetch(filename)
    suffix = path.suffix.lower()
    if suffix == ".csv":
        df = pd.read_csv(path, **kwargs)
    elif suffix in (".xlsx", ".xls"):
        df = pd.read_excel(path, **kwargs)
    elif suffix == ".dta":
        kwargs.setdefault("convert_categoricals", False)
        df = pd.read_stata(path, **kwargs)
    else:
        raise ValueError(f"unknown data format: {filename}")
    return _float(df) if isinstance(df, pd.DataFrame) else df


if __name__ == "__main__":
    for f in FILES:
        fetch(f)
    print(CACHE, len(FILES), "files")
