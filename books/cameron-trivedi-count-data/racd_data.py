"""Load the data of Cameron and Trivedi, *Regression Analysis of Count
Data*, 2nd edition (Econometric Society Monograph 53, Cambridge University
Press, 2013).

The authors publish the programs, output and data of every chapter on the
book's site, https://cameron.econ.ucdavis.edu/racd2/RACD2programs.html, as
one zip file, https://cameron.econ.ucdavis.edu/racd2/racd2_june072013.zip.
This module downloads that zip once into ``~/.cache/racd-data`` (override
with ``RACD_CACHE``) and keeps the Stata data sets from it. The Stata and R
programs are in ``original/``.

``read("racd03data")`` returns a data set as a pandas DataFrame (Stata value
labels not applied; ``read(name, labels=True)`` applies them). The data sets
by chapter:

- 1: ``racd01asthmadata``; 3 (and 1): ``racd03data`` (doctor visits,
  Cameron and Trivedi 1986); 5: ``racd05data`` (takeover bids);
- 6 and 8: ``racd06data1healthcare`` (Deb and Trivedi 1997),
  ``racd06data2rectrips``, ``racd06data3fertilityswiss``,
  ``racd06data4fertilitybritish``;
- 7: ``racd07data1strikes``, ``racd07data2stocktrades``;
- 4, 9 and 11: ``racd09data`` (patents, Hall, Griliches and Hausman 1986);
- 10: ``racd10data`` (Deb and Trivedi 2006);
- ``simresults``: saved simulation results (Chapter 6.6). Chapters 12 and
  13 generate their data.

``python racd_data.py`` downloads everything and lists the data sets.
"""

from __future__ import annotations

import io
import os
import time
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd

ZIP_URL = "https://cameron.econ.ucdavis.edu/racd2/racd2_june072013.zip"
CACHE = Path(os.environ.get("RACD_CACHE", Path.home() / ".cache" / "racd-data"))

DATASETS = ["racd01asthmadata", "racd03data", "racd05data", "racd06data1healthcare",
            "racd06data2rectrips", "racd06data3fertilityswiss", "racd06data4fertilitybritish",
            "racd07data1strikes", "racd07data2stocktrades", "racd09data", "racd10data",
            "simresults"]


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
    name = name.removesuffix(".dta")
    if name not in DATASETS:
        raise KeyError(f"{name}: not one of {names()}")
    p = CACHE / f"{name}.dta"
    if not p.exists():
        fetch_all()
    return p


def read(name: str, labels: bool = False) -> pd.DataFrame:
    """A data set as a DataFrame; value labels applied only if ``labels``."""
    return pd.read_stata(path(name), convert_categoricals=labels)


if __name__ == "__main__":
    fetch_all()
    for n in names():
        print(f"{n:28s} {read(n).shape}")
    print(f"data in {CACHE}")
