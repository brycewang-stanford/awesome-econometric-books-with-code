"""Load the data of van der Laan, Coyle, Hejazi, Malenica, Phillips and Hubbard,
*Targeted Learning in R: Causal Data Science with the tlverse Software Ecosystem*
(online draft, https://tlverse.org/tlverse-handbook/).

The handbook reads its data from several places: CSV files in the tlverse
GitHub repositories, the data sets of the tlverse R packages sl3 and
tmle3mopttx, a CSV file of David Benkeser's Super Learner lecture, and R's
built-in ``AirPassengers``. This module downloads each of them once, at a
pinned commit (the package commits are the ones in the handbook's
``renv.lock``), into ``~/.cache/tlv-data`` (override with ``TLV_CACHE``).
``AirPassengers`` comes from the Rdatasets collection
(https://github.com/vincentarelbundock/Rdatasets), a CSV copy of R's
``datasets`` package.

``read("washb_data")`` returns one data set as a pandas DataFrame (R factors
become pandas categoricals). ``names()`` lists the data sets.

    python tlv_data.py       # downloads everything and lists the data sets
"""

from __future__ import annotations

import os
import time
import urllib.request
import warnings
from pathlib import Path

import pandas as pd

RAW = "https://raw.githubusercontent.com/"
HANDBOOK = RAW + "tlverse/tlverse-handbook/29316935ae82a7c4a8516bf662a67ab605c369e4/"
TLDATA = RAW + "tlverse/tlverse-data/32a132e434a44c3f173bc18b65b7ec9efdf10c34/"
SL3 = RAW + "tlverse/sl3/de445c210eefa5aa9dd4c0d1fab8126f0d7c5eeb/"            # sl3 1.4.5
MOPTTX = RAW + "tlverse/tmle3mopttx/c8c675f051bc5ee6d51fa535fe6dc80791d4d1b7/"  # tmle3mopttx 1.0.0
DEMING = RAW + "tlverse/deming2019-workshop/9a16f5afa9afb09aad6142ab1ff51fcae4bdd255/"
SLLECTURE = RAW + "benkeser/sllecture/3b18844d0864440e3ee775a41e240e5ae2edd721/"
RDATASETS = RAW + "vincentarelbundock/Rdatasets/1dcc2bf5f955cc1224a3e1307256e1fe86b68dae/"
CACHE = Path(os.environ.get("TLV_CACHE", Path.home() / ".cache" / "tlv-data"))

# data set -> (URL, where the handbook uses it)
DATASETS = {
    "washb_data": (TLDATA + "wash-benefits/washb_data.csv",
                   "WASH Benefits Bangladesh trial (Chapters 3, 5-7, 9, 10)"),
    "AirPassengers": (RDATASETS + "csv/datasets/AirPassengers.csv",
                      "R's monthly airline passengers 1949-1960 (Chapter 5, time-series cross-validation)"),
    "chspred": (SLLECTURE + "chspred.csv",
                "Cardiovascular Health Study, myocardial infarction (Chapter 6 exercises)"),
    "cpp": (SL3 + "data/cpp.rda", "Collaborative Perinatal Project, from sl3 (Chapter 7 exercise)"),
    "data_bin": (MOPTTX + "data/data_bin.rda",
                 "simulated data with a binary treatment, from tmle3mopttx (Chapter 8)"),
    "data_cat_realistic": (MOPTTX + "data/data_cat_realistic.rda",
                           "simulated data with a categorical treatment, from tmle3mopttx (Chapter 8)"),
    "veteran": (DEMING + "data/veteran.csv",
                "Veterans' Administration lung cancer trial (draft survival chapter, 11-tmle3survival.Rmd, not in the online book)"),
    "NHEFS": (HANDBOOK + "data/NHEFS.csv",
              "NHANES I Epidemiologic Follow-up Study; in the handbook's data folder, no chapter reads it"),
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
    url = DATASETS[name][0]
    p = CACHE / f"{name}{Path(url).suffix}"
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(url))
    return p


def fetch_all() -> None:
    for name in DATASETS:
        path(name)


def read(name: str) -> pd.DataFrame:
    p = path(name)
    if p.suffix == ".rda":
        import rdata

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")   # "Unknown encoding. Assumed ASCII."
            obj = rdata.read_rda(p)[name]
        df = pd.DataFrame(obj).reset_index(drop=True)
        df.columns = [str(c) for c in df.columns]
        return df
    df = pd.read_csv(p)
    if name == "AirPassengers":   # Rdatasets adds a row-name column
        df = df.drop(columns="rownames")
    return df


if __name__ == "__main__":
    fetch_all()
    for name in names():
        print(f"{name:20s} {read(name).shape}")
    print(f"data in {CACHE}")
