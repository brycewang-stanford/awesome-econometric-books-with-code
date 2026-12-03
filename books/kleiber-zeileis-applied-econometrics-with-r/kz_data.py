"""Load the data of Kleiber and Zeileis, *Applied Econometrics with R*.

The book's data sets ship with the R package AER (and a few with sandwich,
plm, strucchange and base R). This module downloads the ``.rda`` files once,
at fixed versions of the CRAN packages (GitHub mirror ``cran/<package>``),
into ``~/.cache/kz-aer-data`` (override with ``KZ_CACHE``) and reads them
with ``pyreadr``, so R is not needed. ``UKDriverDeaths`` is part of base R
and comes from the Rdatasets collection at a fixed commit.

``load("CPS1988")`` returns a DataFrame: R factors become pandas
categoricals with R's level order, integers become ``float64``, and a time
series gets the columns ``time`` (R's ``time()``), ``year`` and ``period``
(quarter or month; 1 for annual and daily series).

``python kz_data.py`` downloads everything and also writes one CSV per data
set into the cache (factors as their labels) for the Stata do-files.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

VERSIONS = {"AER": "1.2-17", "sandwich": "3.1-1", "plm": "2.6-6", "strucchange": "1.5-4"}
RDATASETS = "1dcc2bf5f955cc1224a3e1307256e1fe86b68dae"
CACHE = Path(os.environ.get("KZ_CACHE") or Path.home() / ".cache" / "kz-aer-data")

# data set -> package; "datasets" = base R, read from Rdatasets
SOURCES = {
    "Journals": "AER", "CPS1985": "AER", "CPS1988": "AER", "USMacroG": "AER", "Grunfeld": "AER",
    "OECDGrowth": "AER", "SwissLabor": "AER", "MurderRates": "AER", "RecreationDemand": "AER",
    "Affairs": "AER", "BankWages": "AER", "UKNonDurables": "AER", "PepperPrice": "AER",
    "MarkPound": "AER", "Equipment": "AER", "PublicSchools": "sandwich", "EmplUK": "plm",
    "GermanM1": "strucchange", "UKDriverDeaths": "datasets",
}
# R's tsp() of the time series: start, frequency
TSP = {"USMacroG": (1950, 4), "UKNonDurables": (1955, 4), "PepperPrice": (1973.75, 12),
       "MarkPound": (1, 1), "UKDriverDeaths": (1969, 12), "GermanM1": (1961, 4)}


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


def fetch(name: str) -> Path:
    """Path of the raw file of a data set in the cache, downloading it once."""
    pkg = SOURCES[name]
    if pkg == "datasets":
        path = CACHE / f"{name}.raw.csv"
        url = (f"https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/{RDATASETS}"
               f"/csv/datasets/{name}.csv")
    else:
        path = CACHE / f"{name}.rda"
        url = f"https://raw.githubusercontent.com/cran/{pkg}/{VERSIONS[pkg]}/data/{name}.rda"
    if not path.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(path.suffix + ".part")
        tmp.write_bytes(_download(url))
        tmp.replace(path)
    return path


def load(name: str) -> pd.DataFrame:
    path = fetch(name)
    if path.suffix == ".csv":
        df = pd.read_csv(path).drop(columns=["rownames", "time"], errors="ignore")
    else:
        import pyreadr

        df = next(iter(pyreadr.read_r(str(path)).values()))
        if df.shape[1] == 1 and df.columns[0] == name:
            df.columns = ["value"]
    if df.index.dtype == object and not df.index.equals(pd.RangeIndex(len(df))):
        df.index.name = "rownames"
    for col in df.columns:
        if df[col].dtype == object:  # an R integer column with NA
            num = pd.to_numeric(df[col], errors="coerce")
            if num.notna().sum() == df[col].notna().sum():
                df[col] = num
        if pd.api.types.is_numeric_dtype(df[col]) and not pd.api.types.is_bool_dtype(df[col]):
            df[col] = df[col].astype(np.float64)
    if name in TSP:
        start, freq = TSP[name]
        k = np.arange(len(df))
        t0 = round(start * freq)
        df["time"] = (t0 + k) / freq
        df["year"] = ((t0 + k) // freq).astype(float)
        df["period"] = ((t0 + k) % freq + 1).astype(float)
    return df


def write_csv(name: str) -> Path:
    """The data set as CSV for Stata (factors as labels, row names in ``rownames``)."""
    out = CACHE / f"{name}.csv"
    df = load(name)
    keep_index = df.index.name == "rownames"
    df.to_csv(out, index=keep_index, float_format=None)
    return out


if __name__ == "__main__":
    for n in SOURCES:
        write_csv(n)
    print(CACHE, len(SOURCES), "data sets")
