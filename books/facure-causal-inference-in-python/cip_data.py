"""Load the data of Facure, *Causal Inference in Python* (O'Reilly, 2023).

The book's data sets are in the ``causal-inference-in-python/data`` folder of
https://github.com/matheusfacure/causal-inference-in-python-code. This module
downloads a file once, at a fixed commit of that repository, into
``~/.cache/facure-cip-data`` (override with ``FACURE_CIP_CACHE``).
``python cip_data.py`` downloads everything (about 32 MB); run it once
before the Stata do-files, which read the same cache.

``read("risk_data.csv")`` returns the file as ``pd.read_csv`` reads it, with
every numeric column as ``float64`` (Stata reads the CSV files with
``asdouble``).

Simulated data (the book's own ``np.random`` draws), random predictions and
other numbers the chapter scripts make are written to ``<cache>/sim/`` with
:func:`save_sim`; the do-files read them from there, so both programs use the
same draws. Run a chapter script before its do-file.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

COMMIT = "db72a50981618cd4f55c7d63863b40a0913e93ec"
URL = ("https://raw.githubusercontent.com/matheusfacure/causal-inference-in-python-code/"
       f"{COMMIT}/causal-inference-in-python/data/")
CACHE = Path(os.environ.get("FACURE_CIP_CACHE") or Path.home() / ".cache" / "facure-cip-data")
SIM = CACHE / "sim"

FILES = [
    "cross_sell_email.csv", "daily_restaurant_sales.csv", "discount_data.csv",
    "email_obs_data.csv", "email_rnd_data.csv", "enem_scores.csv", "interest_rate.csv",
    "management_training.csv", "offline_mkt_staggered.csv", "online_mkt.csv",
    "online_mkt_cov.csv", "prime_card.csv", "prime_card_discontinuity.csv", "rec_ab_test.csv",
    "risk_data.csv", "risk_data_rnd.csv", "sb_exp_every.csv", "sb_exp_opt.csv",
    "short_offline_mkt_all_regions.csv", "short_offline_mkt_south.csv", "spend_data.csv",
    "spend_data_rnd.csv", "xmas_sales.csv",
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


def _float(df: pd.DataFrame) -> pd.DataFrame:
    for col in df.columns:
        if pd.api.types.is_numeric_dtype(df[col]) and not pd.api.types.is_bool_dtype(df[col]) \
                and df[col].dtype != np.float64:
            df[col] = df[col].astype(float)
    return df


def read(filename: str, **kwargs) -> pd.DataFrame:
    return _float(pd.read_csv(fetch(filename), **kwargs))


def save_sim(df: pd.DataFrame, name: str) -> Path:
    """Write simulated draws (or predictions) for the do-files to read."""
    SIM.mkdir(parents=True, exist_ok=True)
    path = SIM / name
    df.to_csv(path, index=False, float_format="%.17g")
    return path


if __name__ == "__main__":
    for f in FILES:
        fetch(f)
    print(CACHE, len(FILES), "files")
