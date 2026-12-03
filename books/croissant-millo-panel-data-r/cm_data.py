"""Load the datasets of Croissant and Millo, *Panel Data Econometrics with R*.

The book's data (and, in the help pages' examples, its code) are in the
authors' CRAN package [pder](https://cran.r-project.org/package=pder).
``read_data("TobinQ")`` downloads ``data/TobinQ.rda`` from the read-only
GitHub mirror of the package (github.com/cran/pder) at a pinned commit,
keeps it under ``~/.cache/pder-data`` (override with ``PDER_CACHE``), reads
it with ``pyreadr`` and returns a DataFrame. R factors are kept as strings
(their labels); ``codes()`` gives R's ``as.integer(factor)`` when a script
needs it.

Run ``python cm_data.py`` once before the Stata do-files: it writes every
dataset the book uses as a ``.dta`` file to the same cache (factors as
their integer codes with value labels), the spatial weights matrices
``usaw49`` and ``etw`` as CSV files, and the random draws of the
simulations (drawn once with a fixed seed, so that both programs use the
same numbers).
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

COMMIT = "498bba1227ac15add830996f5cf80498b63a052d"  # pder 1.0-2 (CRAN mirror)
URL = f"https://raw.githubusercontent.com/cran/pder/{COMMIT}/data/{{name}}.rda"
CACHE = Path(os.environ.get("PDER_CACHE", Path.home() / ".cache" / "pder-data"))

DATASETS = [
    "Tileries", "TobinQ", "ForeignTrade", "TurkishBanks", "TexasElectr", "DemocracyIncome25",
    "DemocracyIncome", "RDSpillovers", "HousePricesUS", "SeatBelt", "TradeEU", "Reelection",
    "MagazinePrices", "LateBudgets", "Donors", "GiantsShoulders", "Dialysis", "EvapoTransp",
]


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
    """Return the path of ``<name>.rda`` in the cache, downloading it once."""
    path = CACHE / f"{name}.rda"
    if not path.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        path.write_bytes(_download(URL.format(name=name)))
    return path


def _numeric(s: pd.Series) -> pd.Series:
    """Integer columns with NA come back as objects: make them floats."""
    conv = pd.to_numeric(s, errors="coerce")
    return conv.astype(float) if conv.notna().sum() == s.notna().sum() else s


def read_data(name: str) -> pd.DataFrame:
    """Return the pder dataset ``name`` with factors as strings."""
    import pyreadr

    res = pyreadr.read_r(str(fetch(name)))
    df = res[name] if name in res else next(iter(res.values()))
    df = df.reset_index(drop=True)
    for col in df.columns:
        if isinstance(df[col].dtype, pd.CategoricalDtype):
            df[col] = df[col].astype(object).where(df[col].notna(), None)
        elif pd.api.types.is_bool_dtype(df[col]):
            df[col] = df[col].astype(float)
        elif pd.api.types.is_numeric_dtype(df[col]) and df[col].dtype != np.float64:
            df[col] = df[col].astype(float)
        elif df[col].dtype == object:
            df[col] = _numeric(df[col])
    return df


def read_matrix(name: str) -> np.ndarray:
    """A spatial weights matrix of the package (``usaw49``, ``etw``)."""
    import pyreadr

    res = pyreadr.read_r(str(fetch(name)))
    return next(iter(res.values())).to_numpy(dtype=float)


def codes(name: str) -> pd.DataFrame:
    """``read_data`` with every factor replaced by R's ``as.integer(factor)``."""
    import pyreadr

    res = pyreadr.read_r(str(fetch(name)))
    df = (res[name] if name in res else next(iter(res.values()))).reset_index(drop=True)
    for col in df.columns:
        if isinstance(df[col].dtype, pd.CategoricalDtype):
            df[col] = df[col].cat.codes.astype(float) + 1
            df.loc[df[col] == 0, col] = np.nan
        elif pd.api.types.is_bool_dtype(df[col]) or pd.api.types.is_numeric_dtype(df[col]):
            df[col] = df[col].astype(float)
        else:
            df[col] = _numeric(df[col])
    return df


def write_dta(name: str) -> Path:
    """Write ``<name>.dta`` for the Stata do-files: numbers as doubles, factors
    as their R codes with the labels attached as value labels."""
    out = CACHE / f"{name}.dta"
    if not out.exists():
        import pyreadr

        res = pyreadr.read_r(str(fetch(name)))
        raw = (res[name] if name in res else next(iter(res.values()))).reset_index(drop=True)
        df = codes(name)
        df.columns = [c.replace(".", "_") for c in df.columns]
        labels = {}
        for c, rc in zip(df.columns, raw.columns):
            if isinstance(raw[rc].dtype, pd.CategoricalDtype):
                labels[c] = {i + 1: str(v)[:80] for i, v in enumerate(raw[rc].cat.categories)}
        df.to_stata(out, write_index=False, version=118, value_labels=labels or None)
    return out


# --- simulations -------------------------------------------------------------
# R's set.seed() draws cannot be reproduced outside R, so each simulation is
# drawn once here with NumPy and both programs read the same numbers.

def sim_ch09_spurious(reps: int = 1000) -> pd.DataFrame:
    """Example 9-7: N(0,1) innovations for the spurious-regression experiments:
    for rho = 0.2 and 1 with T = 40 (series y and x), and for the Dickey-Fuller
    experiment with T = 100 (series y only); one row per replication and period."""
    rng = np.random.default_rng(907)
    rows = []
    for exp, T in (("r02", 40), ("r1", 40), ("df", 100)):
        ey, ex = rng.standard_normal((reps, T)), rng.standard_normal((reps, T))
        rows.append(pd.DataFrame({"exp": exp, "rep": np.repeat(np.arange(1, reps + 1), T),
                                  "t": np.tile(np.arange(1, T + 1), reps),
                                  "ey": ey.ravel().round(12), "ex": ex.ravel().round(12)}))
    return pd.concat(rows, ignore_index=True)


SIMS = {"sim_ch09_spurious": sim_ch09_spurious}


def sim(name: str) -> pd.DataFrame:
    """The draws of simulation ``name``, written once to ``<cache>/<name>.csv``."""
    out = CACHE / f"{name}.csv"
    if not out.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        SIMS[name]().to_csv(out, index=False)
    return pd.read_csv(out)


if __name__ == "__main__":
    for d in DATASETS:
        write_dta(d)
    for m in ("usaw49", "etw"):
        np.savetxt(CACHE / f"{m}.csv", read_matrix(m), delimiter=",", fmt="%.17g")
    for s in SIMS:
        sim(s)
    print(CACHE, len(DATASETS), "datasets,", len(SIMS), "simulations")
