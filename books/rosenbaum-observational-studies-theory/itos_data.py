"""Load the data of Rosenbaum, *An Introduction to the Theory of Observational Studies* (2025).

The book's data and R code are in Rosenbaum's R package iTOS on CRAN
(https://cran.r-project.org/package=iTOS); the book also uses his packages
weightedRank and tightenBlock, which carry more of its data sets. This module
downloads the ``data/*.rda`` files of iTOS 1.0.3, weightedRank 0.7.2 and
tightenBlock 0.1.8 from the CRAN mirror on GitHub (https://github.com/cran,
one release tag each) once into ``~/.cache/itos-data`` (override with
``ITOS_CACHE``).

``read("binge")`` returns one data set as a pandas DataFrame (R factors become
pandas categoricals). ``names()`` lists the data sets.

    python itos_data.py      # downloads everything and lists the data sets
"""

from __future__ import annotations

import os
import time
import urllib.request
import warnings
from pathlib import Path

import pandas as pd

MIRROR = "https://raw.githubusercontent.com/cran/"
CACHE = Path(os.environ.get("ITOS_CACHE", Path.home() / ".cache" / "itos-data"))

# data set -> (package/version, title of its help page)
DATASETS = {
    "aHDL": ("iTOS/1.0.3", "Alcohol and HDL cholesterol (NHANES 2013-2016, 406 matched sets of 4)"),
    "binge": ("iTOS/1.0.3", "Binge drinking and high blood pressure (NHANES, unmatched)"),
    "bingeM": ("iTOS/1.0.3", "Binge drinking and high blood pressure, matched with two control groups"),
    "aBP": ("weightedRank/0.7.2", "Binge drinking and blood pressure"),
    "aHDLe": ("weightedRank/0.7.2", "HDL cholesterol and light daily alcohol 2013-2020"),
    "Peri24and15": ("weightedRank/0.7.2", "Periodontal disease and smoking in a mixed block design"),
    "PeriND": ("weightedRank/0.7.2", "New designs for an observational study of periodontal disease and smoking"),
    "aHDLt": ("tightenBlock/0.1.8", "Alcohol and HDL cholesterol (tightenBlock version)"),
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


def names() -> list[str]:
    return list(DATASETS)


def path(name: str) -> Path:
    if name not in DATASETS:
        raise KeyError(f"{name!r} is not one of {names()}")
    p = CACHE / f"{name}.rda"
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(f"{MIRROR}{DATASETS[name][0]}/data/{name}.rda"))
    return p


def fetch_all() -> None:
    for name in DATASETS:
        path(name)


def read(name: str) -> pd.DataFrame:
    """One data set as a DataFrame, as R's ``data(name)`` loads it."""
    import rdata

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")   # "Unknown encoding. Assumed ASCII."
        obj = rdata.read_rda(path(name))[name]
    df = pd.DataFrame(obj)
    df.columns = [str(c) for c in df.columns]
    return df.reset_index(drop=True)


if __name__ == "__main__":
    fetch_all()
    for name in names():
        print(f"{name:10s} {read(name).shape}")
    print(f"data in {CACHE}")
