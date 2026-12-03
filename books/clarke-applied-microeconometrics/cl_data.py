"""Load the data of Clarke, *Applied Microeconometrics* (MIT Press, 2026).

The author publishes every dataset of the book as an asset of the release
``data-v1`` of https://github.com/damiancclarke/microeconometrics-data (see
the book's page "Downloading the Data"). This module downloads a file once
into ``~/.cache/clarke-data`` (override with ``CLARKE_CACHE``);
``python cl_data.py`` downloads all the files the chapters use. The Stata
do-files read the same cache.

``read("Bari_et_al_2024.dta")`` returns the Stata file with value labels
not applied and every numeric column as ``float64`` (Stata evaluates
expressions in double precision). The book's own code reads some files as
CSV; the ``.dta`` twin of each file holds the same data and keeps Stata's
storage types, so both programs start from identical numbers.

Chapter 5's twin-instrument examples use the author's 10 per cent sample
``Bhalotra_Clarke_10percent_2020`` (137 MB) instead of the full 1.4 GB file.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

RELEASE = "data-v1"
URL = f"https://github.com/damiancclarke/microeconometrics-data/releases/download/{RELEASE}/"
CACHE = Path(os.environ.get("CLARKE_CACHE") or Path.home() / ".cache" / "clarke-data")

FILES = [
    "Bari_et_al_2024.dta", "Banerjee_et_al_2021.dta", "Chong_et_al_2016.dta",
    "Dehejia_Wahba_2002.dta", "Almond_et_al_2005.dta", "Millimet_Tchernis_2009.dta",
    "Porter_Serra_2020.dta", "Stevenson_Wolfers_2006.dta", "Abadie_et_al_2010.dta",
    "Finkelstein_et_al_2012.dta", "Clingingsmith_et_al_2009.dta",
    "Bhalotra_Clarke_10percent_2020.dta", "Duflo_et_al_2024.dta",
    "Hansen_2015.dta", "Angrist_Lavy_1999.dta", "Holden_2016.dta",
    "Charness_Gneezy_2009.dta", "LondonoVelez_et_al_2020.dta", "Carneiro_et_al_2017.dta",
    "Farrell_2015.dta", "Belloni_et_al_2014.dta", "Oreopoulos_2011.dta",
]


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


def fetch(filename: str) -> Path:
    """Path of a data file in the cache, downloading it once."""
    path = CACHE / filename
    if not path.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(path.suffix + ".part")
        tmp.write_bytes(_download(URL + filename))
        tmp.replace(path)
    return path


def _float(df: pd.DataFrame) -> pd.DataFrame:
    for col in df.columns:
        if pd.api.types.is_numeric_dtype(df[col]) and not pd.api.types.is_bool_dtype(df[col]) \
                and df[col].dtype != np.float64:
            df[col] = df[col].astype(float)
    return df


def read(filename: str, **kwargs) -> pd.DataFrame:
    path = fetch(filename)
    kwargs.setdefault("convert_categoricals", False)
    return _float(pd.read_stata(path, **kwargs))


if __name__ == "__main__":
    for f in FILES:
        print(fetch(f))
    print(CACHE, len(FILES), "files")
