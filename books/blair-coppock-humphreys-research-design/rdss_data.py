"""Load the data of Blair, Coppock and Humphreys, *Research Design in the Social Sciences* (2023).

The book's companion R package rdss on CRAN
(https://cran.r-project.org/package=rdss) holds the data sets its examples
use. This module downloads the package's ``data/*.rda`` files, version
1.0.16, from the CRAN mirror on GitHub (https://github.com/cran/rdss, tag
``1.0.16``) once into ``~/.cache/rdss-data`` (override with ``RDSS_CACHE``).

``read("lapop_brazil")`` returns one data set as a pandas DataFrame (R
factors become pandas categoricals). ``fairfax`` is an R ``sf`` object: its
attribute columns come through, and its ``geometry`` column holds the raw R
polygon objects, not shapes Python can draw. ``names()`` lists the data sets.

The book's design declarations and diagnosis objects, which ``rdss::
get_replication_file()`` loads from Harvard Dataverse (doi:10.7910/DVN/HYVPO5),
are R objects, not data, and are not downloaded here.

    python rdss_data.py      # downloads everything and lists the data sets
"""

from __future__ import annotations

import os
import time
import urllib.request
import warnings
from pathlib import Path

import pandas as pd

MIRROR = "https://raw.githubusercontent.com/cran/"
CACHE = Path(os.environ.get("RDSS_CACHE", Path.home() / ".cache" / "rdss-data"))

# data set -> (package/version, title of its help page)
DATASETS = {name: ("rdss/1.0.16", title) for name, title in [
    ("bonilla_tillery", "Replication data for Bonilla and Tillery (2020), APSR"),
    ("clingingsmith_etal", "Replication data for Clingingsmith, Khwaja and Kremer (2009), QJE"),
    ("fairfax", "Shapefile of Fairfax County, Virginia, voting precincts (sf object)"),
    ("foos_etal", "Replication data for Foos, John, Muller and Cunningham (2021), JOP"),
    ("la_voter_file", "Voter file sample for Los Angeles County"),
    ("lapop_brazil", "Teaching data based on the 2018/19 LAPOP AmericasBarometer survey of Brazil"),
]}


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
        print(f"{name:20s} {read(name).shape}")
    print(f"data in {CACHE}")
