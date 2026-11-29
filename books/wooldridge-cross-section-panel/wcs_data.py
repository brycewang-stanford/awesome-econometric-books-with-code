"""Load the datasets of Wooldridge, *Econometric Analysis of Cross Section
and Panel Data*.

The data are published by Stata Press as one zip of Stata files,
https://www.stata.com/texts/eacsap/. ``read_data("mroz")`` downloads it once,
keeps the ``.dta`` files under ``~/.cache/wcs-data`` (override with
``WCS_CACHE``) and returns the dataset as a DataFrame. Numeric columns are
``float64``: ``float32`` values convert exactly, and integer columns become
floats because Stata evaluates every expression in double precision. Value
labels are not converted.

Run ``python wcs_data.py`` once before the Stata do-files: they read the
same cache.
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

URL = "https://www.stata.com/texts/eacsap/eacsap.zip"
CACHE = Path(os.environ.get("WCS_CACHE", Path.home() / ".cache" / "wcs-data"))


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=120) as r:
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
        raise FileNotFoundError(f"{name}.dta is not in the book's data")
    return path


def read_data(name: str) -> pd.DataFrame:
    """Return the dataset ``name`` (``"mroz"``, ``"nls80"``, ``"wagepan"``, ...)."""
    df = pd.read_stata(fetch(name), convert_categoricals=False, convert_dates=False)
    for col in df.columns:
        if pd.api.types.is_numeric_dtype(df[col]) and df[col].dtype != np.float64:
            df[col] = df[col].astype(float)
    return df


if __name__ == "__main__":
    print(fetch("mroz").parent, len(list(CACHE.glob("*.dta"))), "datasets")
