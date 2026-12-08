"""Load the data of Henderson and Parmeter, *Applied Nonparametric Econometrics* (2015).

The authors publish the data and R code of the book on their replication
page, https://www.the-smooth-operators.com/replication , as Google Drive
files: four CSV files, which the R scripts read from a local ``data/``
folder. This module downloads them once into ``~/.cache/anp-data``
(override with ``ANP_CACHE``) and keeps them as downloaded.

Chapter 1 also uses ``age.income`` of the R package SemiPar
(``data(age.income)``), an archived CRAN package: it is read from the CRAN
mirror on GitHub at the tag of its last release, 1.0-4.2.

``write_csv()`` writes CSV copies (``<cache>/csv/<name>.csv``, all digits)
that the Stata reference runs in ``stata/`` import; the chapter scripts
write the numbers both sides must share (bandwidths chosen in Python,
bootstrap draws) to ``<cache>/derived/``.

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
# SemiPar's age.income (Chapter 1, Ullah 1985), CRAN mirror pinned at the 1.0-4.2 release
SEMIPAR = "https://raw.githubusercontent.com/cran/SemiPar/1.0-4.2/data/"
EXTRA = {"age.income": (SEMIPAR + "age.income.txt.gz", "Chapter 1, Ullah (1985), SemiPar 1.0-4.2")}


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
    return list(DATASETS) + list(EXTRA)


def path(name: str) -> Path:
    """The cached file of data set ``name``, downloaded on first use."""
    if name in EXTRA:
        p = CACHE / f"{name}.txt.gz"
        url = EXTRA[name][0]
    else:
        p = CACHE / f"{name}.csv"
        url = DRIVE + DATASETS[name][0]
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(url))
    return p


def derived() -> Path:
    """Folder for the numbers the chapter scripts share with the Stata runs."""
    p = CACHE / "derived"
    p.mkdir(parents=True, exist_ok=True)
    return p


def fetch_all() -> None:
    for name in names():
        path(name)


def read(name: str) -> pd.DataFrame:
    """Data set ``name`` as R's ``read.csv(..., header=TRUE)`` reads it
    (``age.income``: as ``data(age.income)`` loads it)."""
    if name in EXTRA:
        return pd.read_csv(path(name), sep=r"\s+", compression="gzip")
    return pd.read_csv(path(name))


def write_csv() -> Path:
    """CSV copies for Stata in ``<cache>/csv``: names with dots become
    underscores (``hp_data.csv``), columns likewise (``log_income``)."""
    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    for name in names():
        d = read(name)
        d.columns = [c.replace(".", "_") for c in d.columns]
        d.to_csv(out / f"{name.replace('.', '_')}.csv", index=False, float_format="%.17g")
    return out


if __name__ == "__main__":
    fetch_all()
    for name in names():
        d = read(name)
        what = (DATASETS.get(name) or EXTRA[name])[1]
        print(f"{name:20s} {d.shape[0]:6d} x {d.shape[1]:3d}   {what}")
    print(f"data in {CACHE}; CSV copies for Stata in {write_csv()}")
