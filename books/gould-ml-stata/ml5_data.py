"""Load the data of Gould, Pitblado and Poi, *Maximum Likelihood Estimation
with Stata*, 5th edition (Stata Press, 2024).

Stata Press publishes the book's ado-files, do-files and data sets on the
book's support page, https://www.stata-press.com/data/ml5.html, as one zip
file, https://www.stata-press.com/data/ml5/ml5.zip (the same files that
``net get ml5_data`` installs from Stata). This module downloads that zip
once into ``~/.cache/ml5-data`` (override with ``ML5_CACHE``) and keeps the
data sets from it. The ado- and do-files are in ``original/``.

Only three data sets are the book's own. The other examples use the data
that ship with Stata (``sysuse auto``, ``webuse cancer``); this module
downloads Stata Press's copies of those from
https://www.stata-press.com/data/r18/ into the same cache, so that the
chapter scripts and the Stata reference run read the same files.

``read("donuts")`` returns a data set as a pandas DataFrame. Stata value
labels are not applied (the columns keep Stata's numeric codes);
``read(name, labels=True)`` applies them.

``python ml5_data.py`` downloads everything and lists the data sets.
"""

from __future__ import annotations

import io
import os
import time
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd

ZIP_URL = "https://www.stata-press.com/data/ml5/ml5.zip"
STATA_URL = "https://www.stata-press.com/data/r18/"
CACHE = Path(os.environ.get("ML5_CACHE") or Path.home() / ".cache" / "ml5-data")

# The data sets of ml5_data.pkg.
DATASETS = ["donuts", "tablef7-1", "tablef13-1wide"]
# Stata's example data sets that the book's examples load (sysuse/webuse).
STATA = ["auto", "cancer"]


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


def fetch_all() -> None:
    """Download the zip file and Stata's example data sets (once)."""
    CACHE.mkdir(parents=True, exist_ok=True)
    if not all((CACHE / f"{n}.dta").exists() for n in DATASETS):
        with zipfile.ZipFile(io.BytesIO(_download(ZIP_URL))) as z:
            for info in z.infolist():
                name = Path(info.filename).name
                if not info.is_dir() and name.lower().endswith(".dta"):
                    (CACHE / name).write_bytes(z.read(info))
    for n in STATA:
        if not (CACHE / f"{n}.dta").exists():
            (CACHE / f"{n}.dta").write_bytes(_download(f"{STATA_URL}{n}.dta"))


def names() -> list[str]:
    return DATASETS + STATA


def path(name: str) -> Path:
    p = CACHE / (name if name.endswith(".dta") else f"{name}.dta")
    if not p.exists():
        fetch_all()
    if not p.exists():
        raise KeyError(f"{name}: not one of {names()}")
    return p


def read(name: str, labels: bool = False) -> pd.DataFrame:
    """A data set as a DataFrame; value labels applied only if ``labels``.

    Numeric columns are returned as float64 (Stata stores some as float or
    byte, but computes in double precision)."""
    df = pd.read_stata(path(name), convert_categoricals=labels)
    num = df.select_dtypes("number").columns
    return df.astype({c: "float64" for c in num})


if __name__ == "__main__":
    fetch_all()
    for n in names():
        print(f"{n:20s} {read(n).shape}")
    print(f"data in {CACHE}")
