"""Load the datasets of Cattaneo, Idrobo and Titiunik's two RD monographs.

The authors publish the data with their replication code on GitHub:
`CIT_2020_CUP <https://github.com/rdpackages-replication/CIT_2020_CUP>`_
(*Foundations*: Meyersson 2014 and the U.S. Senate data) and
`CIT_2024_CUP <https://github.com/rdpackages-replication/CIT_2024_CUP>`_
(*Extensions*: local randomization, fuzzy, discrete-score, multi-cutoff
and multi-score designs). ``read_data("polecon")`` downloads the ``.dta``
file once, keeps a copy under ``~/.cache/cit-data`` (override with
``CIT_CACHE``) and returns it as a DataFrame whose numeric columns are ``float64``:
``float32`` values convert exactly, and integer columns become floats
because Stata evaluates every expression in double precision (squaring an
``int16`` score in NumPy would overflow).

Run ``python cit_data.py`` once before the Stata do-files: they read the
same cached files.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

RAW = "https://raw.githubusercontent.com/rdpackages-replication/{repo}/main/{file}"
CACHE = Path(os.environ.get("CIT_CACHE", Path.home() / ".cache" / "cit-data"))

# short name -> (repository, file)
SOURCES = {
    "polecon": ("CIT_2020_CUP", "CIT_2020_CUP_polecon.dta"),
    "senate": ("CIT_2020_CUP", "CIT_2020_CUP_senate.dta"),
    "locrand": ("CIT_2024_CUP", "CIT_2024_CUP_locrand.dta"),
    "fuzzy": ("CIT_2024_CUP", "CIT_2024_CUP_fuzzy.dta"),
    "discrete": ("CIT_2024_CUP", "CIT_2024_CUP_discrete.dta"),
    "multicutoff": ("CIT_2024_CUP", "CIT_2024_CUP_multicutoff.dta"),
    "multiscore-nongeo": ("CIT_2024_CUP", "CIT_2024_CUP_multiscore-nongeo.dta"),
    "multiscore-geo": ("CIT_2024_CUP", "CIT_2024_CUP_multiscore-geo.dta"),
}


def _download(url: str, path: Path, tries: int = 4) -> None:
    """Download to a temporary name first, so an interrupted transfer leaves no file."""
    tmp = path.with_name(path.name + ".part")
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=120) as r, open(tmp, "wb") as f:
                f.write(r.read())
            tmp.replace(path)
            return
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)


def fetch(name: str) -> Path:
    """Download the dataset ``name`` into the cache once and return its path."""
    repo, file = SOURCES[name]
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / file
    if not path.exists():
        _download(RAW.format(repo=repo, file=file), path)
    return path


def read_data(name: str) -> pd.DataFrame:
    """Return the dataset ``name`` (``"polecon"``, ``"senate"``, ``"locrand"``, ...)."""
    df = pd.read_stata(fetch(name), convert_categoricals=False)
    # float32 -> float64 is exact, so StatsPAI sees the numbers Stata stores;
    # integers become floats so that arithmetic is done in double, as in Stata.
    for col in df.columns:
        if pd.api.types.is_numeric_dtype(df[col]) and df[col].dtype != np.float64:
            df[col] = df[col].astype(float)
    return df


if __name__ == "__main__":
    for dataset in SOURCES:
        print(fetch(dataset))
