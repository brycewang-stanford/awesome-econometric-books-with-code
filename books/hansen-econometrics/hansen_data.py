"""Load the datasets of Hansen, *Econometrics* (Princeton University Press, 2022).

Bruce Hansen publishes the data at
https://users.ssc.wisc.edu/~behansen/econometrics/ as one zip file.
``read_data("cps09mar")`` downloads it once (about 80 MB), keeps the ``.dta``
files under ``~/.cache/hansen-data`` (override with ``HANSEN_CACHE``) and
returns the dataset as a DataFrame with Stata's variable names. Numeric
columns are ``float64``: ``float32`` values convert exactly, and integer
columns become floats because Stata evaluates every expression in double
precision. Value labels are not converted.

Run ``python hansen_data.py`` once before the Stata do-files: they read the
same cache. It also writes the draws of the simulation exercises (fixed
seeds, so both programs use the same numbers).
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

URL = "https://users.ssc.wisc.edu/~behansen/econometrics/Econometrics%20Data.zip"
CACHE = Path(os.environ.get("HANSEN_CACHE", Path.home() / ".cache" / "hansen-data"))


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=900) as r:
                return r.read()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def fetch(name: str) -> Path:
    """Return the path of ``<name>.dta`` in the cache, downloading the zip once."""
    path = CACHE / f"{name}.dta"
    if not path.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(io.BytesIO(_download(URL))) as z:
            for member in z.namelist():
                if member.endswith(".dta"):
                    (CACHE / Path(member).name).write_bytes(z.read(member))
    if not path.exists():
        raise FileNotFoundError(f"{name}.dta is not in Hansen's data")
    return path


def read_data(name: str) -> pd.DataFrame:
    """Return the dataset ``name`` (``"cps09mar"``, ``"Card1995"``, ``"FRED-QD"``, ...)."""
    df = pd.read_stata(fetch(name), convert_categoricals=False, convert_dates=False)
    for col in df.columns:
        if pd.api.types.is_numeric_dtype(df[col]) and df[col].dtype != np.float64:
            df[col] = df[col].astype(float)
    return df


def f32(values) -> np.ndarray:
    """Round to float, Stata's default storage type for ``generate``."""
    return np.asarray(values, dtype=float).astype("float32").astype(float)


if __name__ == "__main__":
    print(fetch("cps09mar").parent, len(list(CACHE.glob("*.dta"))), "datasets")
