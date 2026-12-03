"""Load the data of Chernozhukov et al., *Applied Causal Inference Powered by ML and AI*.

The book's notebooks (https://github.com/CausalAIBook/MetricsMLNotebooks) read
their data from the ``data/`` folder of that repository. This module downloads
a file once, at a fixed commit, into ``~/.cache/causalml-data`` (override with
``CAUSALML_CACHE``). ``python cml_data.py`` downloads all of them; run it once
before the Stata do-files, which read the same cache.

Random draws (simulated data, train/test splits, cross-fitting folds) are made
in Python by the chapter scripts and written with ``save`` to
``<cache>/sim/``; the do-files read those files, so both programs see the same
numbers. Run a chapter script before its do-file.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

COMMIT = "bdf652a8cb18b4c85815330300e848ac8b7534c7"
URL = f"https://raw.githubusercontent.com/CausalAIBook/MetricsMLNotebooks/{COMMIT}/data/"
CACHE = Path(os.environ.get("CAUSALML_CACHE") or Path.home() / ".cache" / "causalml-data")
SIM = CACHE / "sim"

FILES = [
    "wage2015_subsample_inference.csv", "GrowthData.csv", "401k.csv", "AJR.csv",
    "darfur.csv", "gun_clean.csv", "minwage_data.csv", "progresa.csv", "penn_jae.dat",
]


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


def fetch(filename: str) -> Path:
    """Path of a data file in the cache, downloading it once."""
    path = CACHE / filename
    if not path.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(path.suffix + ".part")
        tmp.write_bytes(_download(URL + filename))
        tmp.replace(path)
    return path


def read(filename: str, **kwargs) -> pd.DataFrame:
    """The file as the notebooks read it, numeric columns as float64."""
    path = fetch(filename)
    if path.suffix == ".dat":
        kwargs.setdefault("sep", r"\s+")
    df = pd.read_csv(path, **kwargs)
    for col in df.columns:
        if pd.api.types.is_numeric_dtype(df[col]) and not pd.api.types.is_bool_dtype(df[col]):
            df[col] = df[col].astype(float)
    return df


def save(df: pd.DataFrame | np.ndarray, name: str) -> Path:
    """Write draws for the do-files to ``<cache>/sim/<name>.csv`` (full precision)."""
    SIM.mkdir(parents=True, exist_ok=True)
    if not isinstance(df, pd.DataFrame):
        arr = np.asarray(df)
        arr = arr.reshape(len(arr), -1)
        df = pd.DataFrame(arr, columns=[f"v{j + 1}" for j in range(arr.shape[1])])
    path = SIM / f"{name}.csv"
    df.to_csv(path, index=False, float_format="%.17g")
    return path


if __name__ == "__main__":
    for f in FILES:
        print(fetch(f))
