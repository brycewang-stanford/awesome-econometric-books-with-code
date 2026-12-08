"""Load the data of Daníelsson, *Financial Risk Forecasting* (Wiley, 2011).

The book's code (https://www.financialriskforecasting.com/book-code/) reads
two files, both published on the same site:

- ``index.csv``: a simulated stock index, one column ``Index`` (prices);
- ``stocks.csv``: prices of three simulated stocks, columns ``A``, ``B``, ``C``.

The site serves the current versions of the files (last changed May 2023,
when the code was updated); there is no versioned copy. This module
downloads them once into ``~/.cache/frf-data`` (override with ``FRF_CACHE``).

``read("index")`` returns the prices as a pandas DataFrame, the way R's
``read.csv('index.csv')`` reads them. The listings then take log returns,
``y = diff(log(price$Index))``.

    python frf_data.py        # download both files once and list them

For the Stata reference runs (``stata/``), ``python frf_data.py`` also
writes CSV copies of the prices to ``<cache>/csv/`` and the random draws of
Chapter 7 to ``<cache>/sim/`` (``write_csv``, ``write_draws``): R's random
numbers cannot be reproduced in Python, so the simulations draw once with
NumPy (``draws``, fixed seeds) and Stata reads the same numbers.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

BASE = "https://www.financialriskforecasting.com/code/"
FILES = {"index": "index.csv", "stocks": "stocks.csv"}
CACHE = Path(os.environ.get("FRF_CACHE") or Path.home() / ".cache" / "frf-data")
CSV = CACHE / "csv"
SIM = CACHE / "sim"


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


def names() -> list[str]:
    """The data sets: ``index`` and ``stocks``."""
    return list(FILES)


def path(name: str) -> Path:
    """The cached CSV file of one data set, downloaded first if needed."""
    p = CACHE / FILES[name]
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        tmp = p.with_suffix(".part")
        tmp.write_bytes(_download(BASE + FILES[name]))
        tmp.replace(p)
    return p


def fetch_all() -> None:
    """Download both files (once)."""
    for name in FILES:
        path(name)


def read(name: str) -> pd.DataFrame:
    """One data set as a pandas DataFrame of prices (float64)."""
    return pd.read_csv(path(name)).astype("float64")


def write_csv() -> None:
    """CSV copies of the prices for Stata (``import delimited ..., asdouble``)."""
    CSV.mkdir(parents=True, exist_ok=True)
    for name in FILES:
        read(name).to_csv(CSV / f"{name}.csv", index=False, float_format="%.17g")


# Chapter 7: the simulated numbers of each listing (R uses set.seed(12) or
# set.seed(1); NumPy's generator with the same seed gives other numbers).
YIELD_SD = 1.5                       # Listing 7.7: daily yield volatility
BS_SIGMA, BS_R, BS_T = 0.2, 0.05, 0.5  # Listing 7.13
VAR_S2, VAR_R = 0.01 ** 2, 0.05        # Listing 7.17
TWO_SIGMA = np.array([[0.01, 0.0005], [0.0005, 0.02]])  # Listing 7.23


def draws(name: str) -> pd.DataFrame:
    """The random numbers of one Chapter 7 listing (fixed seeds, NumPy).

    ``bond8`` / ``bond50000``: yield shifts N(0, 1.5^2) (Listings 7.7, 7.9);
    ``bs``: 10^6 log returns of the futures price (Listing 7.13);
    ``var``: 10^7 daily log returns (Listings 7.17-7.21);
    ``two``: 10^7 bivariate normal returns (Listings 7.23-7.27).
    """
    if name in ("bond8", "bond50000"):
        rng = np.random.default_rng(12)
        r8 = rng.normal(0.0, YIELD_SD, 8)
        r = r8 if name == "bond8" else rng.normal(0.0, YIELD_SD, 50000)
        return pd.DataFrame({"r": r})
    if name == "bs":
        rng = np.random.default_rng(12)
        return pd.DataFrame({"ysim": rng.normal(-0.5 * BS_SIGMA ** 2 * BS_T,
                                                 BS_SIGMA * np.sqrt(BS_T), 10 ** 6)})
    if name == "var":
        rng = np.random.default_rng(1)
        return pd.DataFrame({"ysim": rng.normal(VAR_R / 365 - 0.5 * VAR_S2, np.sqrt(VAR_S2), 10 ** 7)})
    if name == "two":
        rng = np.random.default_rng(12)
        y = rng.multivariate_normal(np.full(2, VAR_R / 365), TWO_SIGMA, size=10 ** 7, method="cholesky")
        return pd.DataFrame({"y1": y[:, 0], "y2": y[:, 1]})
    raise KeyError(name)


def write_draws() -> None:
    """The Chapter 7 draws as Stata files in ``<cache>/sim/``."""
    SIM.mkdir(parents=True, exist_ok=True)
    for name in ("bond8", "bond50000", "bs", "var", "two"):
        draws(name).to_stata(SIM / f"{name}.dta", write_index=False, version=118)


if __name__ == "__main__":
    fetch_all()
    write_csv()
    write_draws()
    for n in names():
        d = read(n)
        print(f"{n:8s} {d.shape[0]:6d} x {d.shape[1]}  {list(d.columns)}")
    print(f"{len(names())} data sets in {CACHE}")
