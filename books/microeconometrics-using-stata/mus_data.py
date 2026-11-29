"""Load the datasets of *Microeconometrics Using Stata* (2nd ed.).

Cameron and Trivedi distribute the data and do-files of the book from Stata
Press (https://www.stata-press.com/data/mus2/). ``read_data("mus203mepsmedexp")``
downloads ``mus2.zip`` once, keeps its ``.dta`` files under
``~/.cache/mus2-data`` (override with ``MUS2_CACHE``) and returns the dataset
as a DataFrame. Numeric columns are ``float64``: ``float32`` values convert
exactly, and integer columns become floats because Stata evaluates every
expression in double precision. Value labels are not converted.

Run ``python mus_data.py`` once before the Stata do-files: they read the same
cache.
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

URL = "https://www.stata-press.com/data/mus2/mus2.zip"
CACHE = Path(os.environ.get("MUS2_CACHE", Path.home() / ".cache" / "mus2-data"))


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
                if member.endswith((".dta", ".csv", ".txt")):
                    (CACHE / Path(member).name).write_bytes(z.read(member))
    if not path.exists():
        raise FileNotFoundError(f"{name}.dta is not in the MUS2 data")
    return path


def read_data(name: str) -> pd.DataFrame:
    """Return the dataset ``name`` (``"mus203mepsmedexp"``, ...)."""
    df = pd.read_stata(fetch(name), convert_categoricals=False, convert_dates=False)
    for col in df.columns:
        if pd.api.types.is_numeric_dtype(df[col]) and df[col].dtype != np.float64:
            df[col] = df[col].astype(float)
    return df


def sim_csv(name: str, n: int, columns: dict, seed: int) -> Path:
    """Random draws written once, so that Stata and Python use the same numbers.

    ``columns`` maps a column name to "uniform" or "normal"; a column
    ``i`` (1..n) is added.
    """
    out = CACHE / f"sim_{name}.csv"
    if not out.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        rng = np.random.default_rng(seed)
        data = {"i": np.arange(1, n + 1)}
        for col, dist in columns.items():
            data[col] = _draw(rng, dist, n).round(12)
        pd.DataFrame(data).to_csv(out, index=False)
    return out


MC_REPS = 1000


def _draw(rng, dist, size):
    if dist == "uniform":
        return rng.random(size)
    if dist == "normal":
        return rng.standard_normal(size)
    if dist == "chi2_1":
        return rng.chisquare(1, size)
    raise ValueError(dist)


def mc_csv(name: str, n: int, columns: dict, seed: int, reps: int = MC_REPS) -> Path:
    """Draws for a Monte Carlo experiment: columns rep, i and one per entry of
    ``columns`` (distribution "uniform", "normal" or "chi2_1"), written once."""
    out = CACHE / f"mc_{name}.csv"
    if not out.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        rng = np.random.default_rng(seed)
        data = {"rep": np.repeat(np.arange(1, reps + 1), n), "i": np.tile(np.arange(1, n + 1), reps)}
        for col, dist in columns.items():
            data[col] = _draw(rng, dist, reps * n).round(12)
        pd.DataFrame(data).to_csv(out, index=False)
    return out


def sample_rows(name: str, n: int, k: int, seed: int) -> Path:
    """Row numbers (1-based) of a random subsample of k out of n, written once:
    the stand-in for Stata's ``sample k, count``."""
    out = CACHE / f"{name}.csv"
    if not out.exists():
        rows = np.sort(np.random.default_rng(seed).choice(n, size=k, replace=False)) + 1
        pd.DataFrame({"row": rows}).to_csv(out, index=False)
    return out


def split_csv(name: str, n: int, seed: int) -> Path:
    """A train indicator (80%) and 5 folds, the stand-in for ``splitsample``."""
    out = CACHE / f"{name}.csv"
    if not out.exists():
        rng = np.random.default_rng(seed)
        train = np.zeros(n, int)
        train[rng.choice(n, size=round(0.8 * n), replace=False)] = 1
        fold = rng.permutation(np.arange(n) % 5) + 1
        pd.DataFrame({"dtrain": train, "foldnum": fold}).to_csv(out, index=False)
    return out


def simulations() -> None:
    """Write every simulated data set the do-files read."""
    sim_csv("ch03_misspec", 50, {"x": "uniform", "u": "normal"}, 10101)
    sim_csv("ch04_predict", 100, {"u": "normal", "x": "normal", "z": "normal"}, 10102)
    mc_csv("ch05_chi2", 150, {"a": "chi2_1", "b": "chi2_1"}, 10103)
    mc_csv("ch05_endog", 150, {"u": "normal", "z": "normal", "v": "normal"}, 10104)
    sim_csv("ch05_chi2_large", 10000, {"a": "chi2_1", "b": "chi2_1"}, 10105)
    sim_csv("ch05_measerr", 10000, {"xs": "normal", "u": "normal", "v": "normal"}, 10106)
    sim_csv("ch06_het", 500, {"x2": "normal", "x3": "normal", "e": "normal"}, 10107)
    sim_csv("ch07_simeq", 1000, {"e1": "normal", "e2": "normal", "f1": "normal", "f2": "normal"}, 10108)
    mc_csv("ch07_weak1000", 1000, {"z": "normal", "v": "normal", "e": "normal"}, 10109)
    mc_csv("ch07_weak100", 100, {"z": "normal", "v": "normal", "e": "normal"}, 10110)
    sim_csv("ch14_semi", 200, {"n1": "normal", "n2": "normal", "n3": "normal", "e": "normal"}, 10111)
    sim_csv("ch15_het", 10000, {"x2": "chi2_1", "n3": "normal", "n4": "normal"}, 10112)
    sim_csv("ch25_rd", 500, {"v": "normal", "e": "normal"}, 10113)
    sim_csv("ch25_fuzzy", 1390, {"u1": "uniform", "u2": "uniform"}, 10114)
    sample_rows("ch25_sample", len(read_data("mus210mepsdocvisyoung")), 2000, 10115)
    psid = read_data("mus202psid92m")
    keep = psid[~((psid.earnings == 0) | psid.earnings.isna() | (psid.earnings > 145000))]
    sample_rows("ch27_sample", len(keep), round(0.05 * len(keep)), 10116)
    sim_csv("ch28_sim", 40, {"z1": "normal", "z2": "normal", "z3": "normal", "e": "normal"}, 10117)
    split_csv("ch28_split", 40, 10118)


if __name__ == "__main__":
    print(fetch("mus203mepsmedexp").parent, len(list(CACHE.glob("*.dta"))), "datasets")
    simulations()
