"""Load the data of Gould, Pitblado and Poi, *Maximum Likelihood Estimation
with Stata*, 5th edition (Stata Press, 2024).

Stata Press publishes the book's ado-files, do-files and data sets on the
book's support page, https://www.stata-press.com/data/ml5.html, as one zip
file, https://www.stata-press.com/data/ml5/ml5.zip (the same files that
``net get ml5_data`` installs from Stata). This module downloads that zip
once into ``~/.cache/ml5-data`` (override with ``ML5_CACHE``) and keeps the
data sets from it. The ado- and do-files are in ``original/``.

Only three data sets are the book's own. The other examples use the data
that ship with Stata (``sysuse``/``webuse``); they are not listed here.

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
CACHE = Path(os.environ.get("ML5_CACHE", Path.home() / ".cache" / "ml5-data"))

# The data sets of ml5_data.pkg.
DATASETS = ["donuts", "tablef7-1", "tablef13-1wide"]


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
    """Download the zip file and unpack its data sets (once)."""
    if all((CACHE / f"{n}.dta").exists() for n in DATASETS):
        return
    CACHE.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(io.BytesIO(_download(ZIP_URL))) as z:
        for info in z.infolist():
            name = Path(info.filename).name
            if not info.is_dir() and name.lower().endswith(".dta"):
                (CACHE / name).write_bytes(z.read(info))


def names() -> list[str]:
    return list(DATASETS)


def path(name: str) -> Path:
    p = CACHE / (name if name.endswith(".dta") else f"{name}.dta")
    if not p.exists():
        fetch_all()
    if not p.exists():
        raise KeyError(f"{name}: not one of {names()}")
    return p


def read(name: str, labels: bool = False) -> pd.DataFrame:
    """A data set as a DataFrame; value labels applied only if ``labels``."""
    return pd.read_stata(path(name), convert_categoricals=labels)


if __name__ == "__main__":
    fetch_all()
    for n in names():
        print(f"{n:20s} {read(n).shape}")
    print(f"data in {CACHE}")
