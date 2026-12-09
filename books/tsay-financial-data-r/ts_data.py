"""Load the data of Tsay, *An Introduction to Analysis of Financial Data with R* (2012).

Tsay publishes the data of every chapter as one zip file on the book's page
at Chicago Booth
(https://faculty.chicagobooth.edu/ruey-s-tsay/research/an-introduction-to-analysis-of-financial-data-with-r).
This module downloads the zip files once into ``~/.cache/tsay-data`` (override
with ``TSAY_CACHE``) and unpacks them flat into ``<cache>/txt``.

``read("m-intcsp7309")`` reads a whitespace-separated text file the way R's
``read.table(..., header=T)`` does. ``read(..., header=False)`` matches
``read.table`` without names (columns ``V1``, ``V2``, ...).

The do-files read the same data as CSV: ``python ts_data.py`` writes
``<cache>/csv/<name>.csv`` (17 significant digits, so Stata reads exactly the
numbers Python reads). Run it once before the do-files.
"""

from __future__ import annotations

import io
import os
import time
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

BASE = "https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/introts/"
ZIPS = ["ch1data", "ch2data", "ch4data", "ch5data", "ch6data", "ch7data"]
CACHE = Path(os.environ.get("TSAY_CACHE", Path.home() / ".cache" / "tsay-data"))
TXT = CACHE / "txt"
CSV = CACHE / "csv"
SIM = CACHE / "sim"

# Files the chapters read (name, header?)
FILES = {
    "d-mmm-0111": True, "m-ibmsp-2611": True,
    "m-ibmsp6709": True, "m-dec12910": True, "q-gnp4710": True, "m-ibm3dx2608": True,
    "m-3m4608": True, "q-gdp4708": True, "d-sp55008": True, "d-vix0810": True,
    "q-ko-earns8309": True, "m-deciles08": True, "w-gs1yr": True, "w-gs3yr": True,
    "q-gdpc96": True, "d-ibm3dx7008": True,
    "m-intcsp7309": True, "d-useu9910": True, "d-sp58010": True, "m-sp56710": True,
    "d-c2c-0110": True, "d-sp500-0110": False, "w-petroprice": True,
    "taq-cat-t-jan042010": True, "taq-cat-cpch-jan042010": False, "taq-cat-t-jan04t082010": True,
    "d-ibm-0110": True, "d-useu0111": True, "d-ibm-rq": True,
}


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
    """Download and unpack every chapter's zip file (once)."""
    TXT.mkdir(parents=True, exist_ok=True)
    for z in ZIPS:
        marker = TXT / f".{z}"
        if marker.exists():
            continue
        with zipfile.ZipFile(io.BytesIO(_download(f"{BASE}{z}.zip"))) as zf:
            for info in zf.infolist():
                name = Path(info.filename).name
                if name.endswith(".txt") and not info.is_dir():
                    (TXT / name).write_bytes(zf.read(info))
        marker.touch()


def path(name: str) -> Path:
    p = TXT / f"{name}.txt"
    if not p.exists():
        fetch_all()
    return p


def read(name: str, header: bool = True) -> pd.DataFrame:
    """A data file as R's ``read.table`` reads it; every column float64."""
    d = pd.read_csv(path(name), sep=r"\s+", header=0 if header else None, engine="python")
    if not header:
        d.columns = [f"V{j + 1}" for j in range(d.shape[1])]
    return d.astype("float64")


def sim_path(name: str) -> Path:
    SIM.mkdir(parents=True, exist_ok=True)
    return SIM / f"{name}.csv"


def write_csv() -> None:
    CSV.mkdir(parents=True, exist_ok=True)
    for name, header in FILES.items():
        d = read(name, header)
        d.columns = [c.lower() for c in d.columns]
        d.to_csv(CSV / f"{name}.csv", index=False, float_format="%.17g")


if __name__ == "__main__":
    fetch_all()
    write_csv()
    print(f"data in {CACHE}")
