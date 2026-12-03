"""Load the datasets of Colonescu's *Principles of Econometrics with R*.

The book reads every dataset from the author's R package
[PoEdata](https://github.com/ccolonescu/PoEdata) (the data of Hill,
Griffiths and Lim, *Principles of Econometrics*, 4th ed.).
``read_data("food")`` downloads ``data/food.rda`` from the package's
repository at a pinned commit, keeps it under ``~/.cache/rpoe4-data``
(override with ``RPOE4_CACHE``), reads it with ``pyreadr`` and returns a
DataFrame. Numeric columns are ``float64``; R factors become their integer
codes as in R's ``as.integer()`` only where a script asks for it.

Run ``python rp_data.py`` once before the Stata do-files: it writes every
dataset the book uses as a ``.dta`` file to the same cache (the do-files
read those), and the random draws of the simulations (drawn once with a
fixed seed, so that both programs use the same numbers).
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

COMMIT = "c41bee8fb53ccdec53961fc9fd85b7b84bd17d1c"  # PoEdata, 2016-05-19
URL = f"https://raw.githubusercontent.com/ccolonescu/PoEdata/{COMMIT}/data/{{name}}.rda"
CACHE = Path(os.environ.get("RPOE4_CACHE", Path.home() / ".cache" / "rpoe4-data"))

DATASETS = [
    "andy", "food", "cps_small", "br", "utown", "table2_2", "wa_wheat", "cps4_small",
    "newbroiler", "pizza4", "edu_inc", "cars", "star", "njmin3", "coke", "cps2", "okun",
    "phillips_aus", "mroz", "truffles", "fultonfish", "usa", "gdp", "fred", "byd",
    "nls_panel", "grunfeld2", "transport", "nels_small", "cola", "olympics",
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


def read_data(name: str) -> pd.DataFrame:
    """Return the PoEdata dataset ``name`` (``"food"``, ``"andy"``, ...)."""
    import pyreadr

    res = pyreadr.read_r(str(fetch(name)))
    df = res[name] if name in res else next(iter(res.values()))
    df = df.reset_index(drop=True)
    for col in df.columns:
        if isinstance(df[col].dtype, pd.CategoricalDtype):
            df[col] = df[col].cat.codes.astype(float) + 1  # R's as.integer(factor)
        elif df[col].dtype == object:  # integer columns with NA come back as objects
            conv = pd.to_numeric(df[col], errors="coerce")
            if conv.notna().sum() == df[col].notna().sum():
                df[col] = conv.astype(float)
        elif pd.api.types.is_numeric_dtype(df[col]) and df[col].dtype != np.float64:
            df[col] = df[col].astype(float)
    return df


def write_dta(name: str) -> Path:
    """Write ``<name>.dta`` (all columns double) for the Stata do-files."""
    out = CACHE / f"{name}.dta"
    if not out.exists():
        df = read_data(name)
        df.columns = [c.replace(".", "_") for c in df.columns]
        df.to_stata(out, write_index=False, version=118)
    return out


# --- simulations -------------------------------------------------------------
# R's set.seed() draws cannot be reproduced outside R, so each simulation is
# drawn once here with NumPy and both programs read the same numbers.

def sim_ch02_subsamples(n: int = 40, c: int = 50, s: int = 38) -> pd.DataFrame:
    """Section 2.5: row numbers (1..n) of 50 bootstrap-style subsamples of size 38."""
    rng = np.random.default_rng(205)
    idx = rng.integers(1, n + 1, size=(c, s))
    return pd.DataFrame({"rep": np.repeat(np.arange(1, c + 1), s), "row": idx.ravel()})


def sim_ch02_mc(n: int = 40, reps: int = 1000) -> pd.DataFrame:
    """Section 2.9: standard normal errors, one column per replication (long form)."""
    rng = np.random.default_rng(209)
    e = rng.standard_normal((reps + 1, n))  # row 0: the single sample of 2.9.1
    return pd.DataFrame({"rep": np.repeat(np.arange(0, reps + 1), n),
                         "i": np.tile(np.arange(1, n + 1), reps + 1),
                         "e": e.ravel().round(12)})


def sim_ch04_resid() -> pd.DataFrame:
    """Section 4.4: x ~ U(0,10), e ~ N(0,1) (300 obs) and x ~ U(-2.5,2.5), e ~ N(0,4^2) (1000 obs)."""
    rng = np.random.default_rng(404)
    x1, e1 = rng.uniform(0, 10, 300), rng.standard_normal(300)
    x2, e2 = rng.uniform(-2.5, 2.5, 1000), 4 * rng.standard_normal(1000)
    pad = lambda a: np.concatenate([a, np.full(1000 - len(a), np.nan)])
    return pd.DataFrame({"i": np.arange(1, 1001), "x1": pad(x1).round(12), "e1": pad(e1).round(12),
                         "x2": x2.round(12), "e2": e2.round(12)})


def sim_ch12() -> pd.DataFrame:
    """Section 12.1-12.2: v (500 N(0,1) draws for the AR(1) series) and vy, vx (1000 each, spurious regression)."""
    rng = np.random.default_rng(1212)
    v = rng.standard_normal(500)
    vy, vx = rng.standard_normal(1000), rng.standard_normal(1000)
    return pd.DataFrame({"t": np.arange(1, 1001),
                         "v": np.concatenate([v, np.full(500, np.nan)]).round(12),
                         "vy": vy.round(12), "vx": vx.round(12)})


SIMS = {"sim_ch02_subsamples": sim_ch02_subsamples, "sim_ch02_mc": sim_ch02_mc,
        "sim_ch04_resid": sim_ch04_resid, "sim_ch12": sim_ch12}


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
    for s in SIMS:
        sim(s)
    print(CACHE, len(DATASETS), "datasets,", len(SIMS), "simulations")
