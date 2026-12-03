"""Load the data of Facure, *Causal Inference for the Brave and True*.

The book's data sets are in the ``causal-inference-for-the-brave-and-true/data``
folder of https://github.com/matheusfacure/python-causality-handbook. This
module downloads a file once, at a fixed commit of that repository, into
``~/.cache/facure-data`` (override with ``FACURE_CACHE``). Chapter 14 uses the
``wage_panel`` data of the ``linearmodels`` package, downloaded from a fixed
commit of its repository. ``python fb_data.py`` downloads everything; run it
once before the Stata do-files, which read the same cache.

``read("wage.csv")`` returns the file as ``pd.read_csv`` reads it, with every
numeric column as ``float64`` (Stata reads the CSV files with ``asdouble``).

Simulated data (the book's own ``np.random`` draws) and the random
train/test splits are made by the chapter scripts and written to
``<cache>/sim/`` with :func:`save_sim`; the do-files read them from there, so
both programs use the same draws. Run a chapter script before its do-file.
"""

from __future__ import annotations

import bz2
import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

COMMIT = "4df1445987d3b6f9824d508863a1a2f0a503e888"
URL = f"https://raw.githubusercontent.com/matheusfacure/python-causality-handbook/{COMMIT}/causal-inference-for-the-brave-and-true/data/"
LM_COMMIT = "d9cdfe0639bd46d0d9ccd4b8afc4a66f1d3b2f49"
LM_URL = f"https://raw.githubusercontent.com/bashtage/linearmodels/{LM_COMMIT}/linearmodels/datasets/wage_panel/wage_panel.csv.bz2"
CACHE = Path(os.environ.get("FACURE_CACHE") or Path.home() / ".cache" / "facure-data")
SIM = CACHE / "sim"

FILES = [
    "ak91.csv", "app_engagement_push.csv", "billboard_impact.csv", "collections_email.csv",
    "customer_features.csv", "customer_transactions.csv", "drinking.csv", "enem_scores.csv",
    "hospital_treatment.csv", "ice_cream_sales.csv", "ice_cream_sales_rnd.csv", "invest_email.csv",
    "invest_email_biased.csv", "invest_email_rnd.csv", "learning_mindset.csv",
    "medicine_impact_recovery.csv", "online_classroom.csv", "sheepskin.csv", "smoking.csv",
    "trainees.csv", "wage.csv",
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
        if filename == "wage_panel.csv":
            data = bz2.decompress(_download(LM_URL))
        else:
            data = _download(URL + filename)
        tmp = path.with_suffix(path.suffix + ".part")
        tmp.write_bytes(data)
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
    """Write simulated draws (or a split indicator) for the do-files to read."""
    SIM.mkdir(parents=True, exist_ok=True)
    path = SIM / name
    df.to_csv(path, index=False, float_format="%.17g")
    return path


if __name__ == "__main__":
    for f in FILES + ["wage_panel.csv"]:
        fetch(f)
    print(CACHE, len(FILES) + 1, "files")
