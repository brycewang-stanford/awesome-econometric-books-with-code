"""Load the datasets of *Principles of Econometrics* (5th ed.).

Hill, Griffiths and Lim publish the data of the book as Stata files with
Adkins and Hill's *Using Stata for Principles of Econometrics* (5th ed.,
Wiley 2018): https://www.stata.com/texts/s4poe5/. ``read_data("food")``
downloads the zip of all 158 ``.dta`` files once, keeps them under
``~/.cache/poe5-data`` (override with ``POE5_CACHE``) and returns the
dataset as a DataFrame. Numeric columns are ``float64``: ``float32`` values
convert exactly, and integer columns become floats because Stata evaluates
every expression in double precision. Value labels are not converted.

Run ``python poe_data.py`` once before the Stata do-files: they read the
same cache. It also writes the simulated data of the Monte Carlo
experiments (drawn once with a fixed seed, so both programs use the same
numbers).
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

URL = "https://www.stata.com/texts/s4poe5/s4poe5_statadata.zip"
CACHE = Path(os.environ.get("POE5_CACHE", Path.home() / ".cache" / "poe5-data"))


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
        raise FileNotFoundError(f"{name}.dta is not in the POE5 data")
    return path


def read_data(name: str) -> pd.DataFrame:
    """Return the dataset ``name`` (``"food"``, ``"br"``, ``"cps5_small"``, ...)."""
    df = pd.read_stata(fetch(name), convert_categoricals=False, convert_dates=False)
    for col in df.columns:
        if pd.api.types.is_numeric_dtype(df[col]) and df[col].dtype != np.float64:
            df[col] = df[col].astype(float)
    return df


MC_REPS = 1000  # replications of the Monte Carlo experiments (the book uses 10,000)


def mc_csv(name: str, n: int = 40, reps: int = MC_REPS, seed: int = 1234567,
           x: str = "fixed", chi2_df: int = 0) -> Path:
    """Random draws for a Monte Carlo experiment, written once.

    Columns ``rep, i, z, u``: ``u`` is a standard normal error draw and ``z``
    the draw behind a random regressor (``x="random"``; with ``x="fixed"``
    it is 0). With ``chi2_df > 0``, ``u`` is a chi-square(``chi2_df``) draw
    instead. Both programs build x and y from these numbers, so their
    replications are identical.
    """
    out = CACHE / f"mc_{name}.csv"
    if not out.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        rng = np.random.default_rng(seed)
        z = rng.standard_normal((reps, n)) if x == "random" else np.zeros((reps, n))
        u = rng.chisquare(chi2_df, (reps, n)) if chi2_df else rng.standard_normal((reps, n))
        pd.DataFrame({
            "rep": np.repeat(np.arange(1, reps + 1), n),
            "i": np.tile(np.arange(1, n + 1), reps),
            "z": z.ravel().round(12),
            "u": u.ravel().round(12),
        }).to_csv(out, index=False)
    return out


def mc_het_csv(design: int, n: int = 100, reps: int = MC_REPS) -> Path:
    """Draws for the heteroskedasticity experiments of Appendix 8E (designs 1-3).

    Columns ``rep, i, a, b, u``: x2 = 1 + 4 a and x3 = 1 + 4 b are uniform on
    (1, 5), ``u`` is the standard normal error draw.
    """
    out = CACHE / f"mc_ch08_design{design}.csv"
    if not out.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        rng = np.random.default_rng([8, design])
        a, b = rng.random((reps, n)), rng.random((reps, n))
        u = rng.standard_normal((reps, n))
        pd.DataFrame({
            "rep": np.repeat(np.arange(1, reps + 1), n), "i": np.tile(np.arange(1, n + 1), reps),
            "a": a.ravel().round(12), "b": b.ravel().round(12), "u": u.ravel().round(12),
        }).to_csv(out, index=False)
    return out


def mc_iv_csv(n: int = 100, reps: int = MC_REPS) -> Path:
    """Draws for the IV experiment of Appendix 10: columns ``rep, i, a, b, z1, z2, z3``.

    The errors are e = a and v = rho a + sqrt(1 - rho^2) b, so that
    corr(e, v) = rho (what Stata's ``drawnorm`` does with a Cholesky factor).
    """
    out = CACHE / "mc_ch10_iv.csv"
    if not out.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        rng = np.random.default_rng(1010)
        draws = {k: rng.standard_normal((reps, n)).ravel().round(12) for k in ("a", "b", "z1", "z2", "z3")}
        pd.DataFrame({"rep": np.repeat(np.arange(1, reps + 1), n), "i": np.tile(np.arange(1, n + 1), reps),
                      **draws}).to_csv(out, index=False)
    return out


def arch_sim_csv(n: int = 200) -> Path:
    """Standard normal draws e_t for the simulated ARCH series of Example 14.2."""
    out = CACHE / "sim_ch14_arch.csv"
    if not out.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        e = np.random.default_rng(101010101).standard_normal(n)
        pd.DataFrame({"time": np.arange(1, n + 1), "e": e.round(12)}).to_csv(out, index=False)
    return out


def mc_tobit_csv(n: int = 200, reps: int = MC_REPS) -> Path:
    """Draws for the Tobit experiment of Appendix 16D: columns ``rep, i, a, u``.

    x = 20 a is uniform on (0, 20) and u is the standard normal error draw.
    """
    out = CACHE / "mc_ch16_tobit.csv"
    if not out.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        rng = np.random.default_rng(1616)
        pd.DataFrame({"rep": np.repeat(np.arange(1, reps + 1), n), "i": np.tile(np.arange(1, n + 1), reps),
                      "a": rng.random((reps, n)).ravel().round(12),
                      "u": rng.standard_normal((reps, n)).ravel().round(12)}).to_csv(out, index=False)
    return out


def simulations() -> None:
    """Write every Monte Carlo data set the do-files read."""
    mc_csv("ch02_fixed_x")
    mc_csv("ch02_random_x", x="random")
    mc_csv("ch05_chi2", chi2_df=4)
    for design in (1, 2, 3):
        mc_het_csv(design)
    mc_iv_csv()
    arch_sim_csv()
    mc_tobit_csv()


if __name__ == "__main__":
    print(fetch("food").parent, len(list(CACHE.glob("*.dta"))), "datasets")
    simulations()
