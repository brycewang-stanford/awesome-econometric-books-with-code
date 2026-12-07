"""Load the data of Henderson and Parmeter, *Applied Nonparametric Econometrics* (2015).

The authors publish the data and R code of the book on their replication
page, https://www.the-smooth-operators.com/replication , as Google Drive
files: four CSV files, which the R scripts read from a local ``data/``
folder. This module downloads them once into ``~/.cache/anp-data``
(override with ``ANP_CACHE``) and keeps them as downloaded.

    from anp_data import read, names
    df = read("hp.data")       # cross-country growth data of Chapters 2-9, 11-12

``python anp_data.py`` downloads everything and lists the data sets.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import pandas as pd

DRIVE = "https://drive.google.com/uc?export=download&id="
CACHE = Path(os.environ.get("ANP_CACHE") or Path.home() / ".cache" / "anp-data")

# data set (the file name without .csv) -> (Google Drive file id, what the page says it is for)
DATASETS = {
    "co2.emissions": ("1-9qSR6d72-eu0g7TB7PAPoOPes4d-Jty", "Chapter 1"),
    "anglin.gencay.1996": ("1UuvqWKfnRbpch1OctstACMYCEJw04Iut", "Chapter 1, housing prices"),
    "hp.data": ("19aReth7lpgRBap6ZdmbXP2FjL9ba2VUd", "Chapters 2-9, 11-12 applications"),
    "hp.data.chapter10": ("1uz-mbdFUfS-ATvnwWH0X17WyEsZYdfvF", "Chapter 10 applications"),
}


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=300) as r:
                data = r.read()
            if data.lstrip()[:15].lower().startswith((b"<!doctype", b"<html")):
                raise OSError(f"{url}: Google Drive sent a web page, not the file")
            return data
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def names() -> list[str]:
    return list(DATASETS)


def path(name: str) -> Path:
    """The cached CSV file of data set ``name``, downloaded on first use."""
    file_id, _ = DATASETS[name]
    p = CACHE / f"{name}.csv"
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(DRIVE + file_id))
    return p


def fetch_all() -> None:
    for name in names():
        path(name)


def read(name: str) -> pd.DataFrame:
    """Data set ``name`` as R's ``read.csv(..., header=TRUE)`` reads it."""
    return pd.read_csv(path(name))


if __name__ == "__main__":
    fetch_all()
    for name in names():
        d = read(name)
        print(f"{name:20s} {d.shape[0]:6d} x {d.shape[1]:3d}   {DATASETS[name][1]}")
    print(f"data in {CACHE}")
