"""Load the data of Hansen, *Probability and Statistics for Economists* (2022).

The author's code archive (https://users.ssc.wisc.edu/~behansen/probability/,
``ProbabilityRCode.zip``) holds the R programs of the book and the one data
file they use, ``cps09mar.txt`` (the March 2009 Current Population Survey,
documented in the data archive of Hansen's *Econometrics*). ``cps()``
downloads the zip once into ``~/.cache/hansen-prob`` (override with
``HPS_CACHE``), writes ``cps09mar.csv`` there with column names, and returns
the data with the hourly wage of the R programs added:

    wage = earnings / (hours * week)        experience = age - education - 6

``python hps_data.py`` prepares the cache and the simulated draws of
Chapter 18; run it once before the Stata do-files, which read the same
files.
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

URL = "https://www.ssc.wisc.edu/~bhansen/probability/ProbabilityRCode.zip"
CACHE = Path(os.environ.get("HPS_CACHE", Path.home() / ".cache" / "hansen-prob"))
# Columns of cps09mar.txt (Hansen's Econometrics data documentation).
COLUMNS = ["age", "female", "hisp", "education", "earnings", "hours", "week",
           "union", "uncov", "region", "race", "marital"]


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


def fetch() -> Path:
    """Return the path of ``cps09mar.csv`` in the cache, downloading once."""
    csv = CACHE / "cps09mar.csv"
    if not csv.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(io.BytesIO(_download(URL))) as z:
            txt = z.read("cps09mar.txt").decode()
        (CACHE / "cps09mar.txt").write_text(txt)
        raw = pd.read_csv(io.StringIO(txt), sep=r"\s+", header=None, names=COLUMNS)
        raw.to_csv(csv, index=False)
    return csv


def cps() -> pd.DataFrame:
    """The CPS extract as the R programs read it, with ``wage``, ``lwage`` and
    ``experience`` added (all columns float64, as Stata computes in double)."""
    df = pd.read_csv(fetch()).astype(float)
    df["wage"] = df["earnings"] / (df["hours"] * df["week"])
    df["lwage"] = np.log(df["wage"])
    df["experience"] = df["age"] - df["education"] - 6
    return df


def sim_draws() -> Path:
    """Write the draws of Figure 18.6 (n = 100 uniform and 100 standard normal
    variables) with a fixed seed; Stata reads the same file."""
    path = CACHE / "sim" / "fig18_6.csv"
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        rng = np.random.default_rng(429)
        pd.DataFrame({"u": rng.uniform(size=100), "z": rng.standard_normal(100)}).to_csv(
            path, index=False, float_format="%.17g")
    return path


if __name__ == "__main__":
    print(fetch(), sim_draws())
