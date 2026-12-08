"""Shared set-up of the chapter scripts of the Khandker–Koolwal–Samad port.

* ``need``: stop the script cleanly (exit status 0, nothing computed) while
  a data file it reads is missing from the cache;
* ``prep``: the variables every do-file builds (``lexptot``, ``lnland``,
  ``vill``), stored as Stata ``float`` like ``generate`` does;
* ``Fit``, ``scalars``, ``ttest_fit``, ``order``, ``f32``: the shape of the
  Stata export (copied from the Murnane–Willett port);
* ``boot_counts``: bootstrap resamples drawn once with NumPy and written to
  the data cache, so that Stata runs on exactly the same resamples.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd

import hie_data

# The controls of the do-files, always in this order.
CONTROLS = ["sexhead", "agehead", "educhead", "lnland", "vaccess", "pcirr", "rice", "wheat",
            "milk", "oil", "egg"]
# iv.do's ranges `agehead-educhead lnland vaccess pcirr rice-oil`, written out in the
# column order of the .dta files (nh year villid thanaid agehead sexhead educhead ...
# rice wheat milk potato egg oil).
IV_EXOG = ["agehead", "sexhead", "educhead", "lnland", "vaccess", "pcirr", "rice", "wheat",
           "milk", "potato", "egg", "oil"]


def need(*names: str) -> None:
    """Stop the script (status 0) when one of the data files ``names`` is missing.

    The World Bank files cannot be downloaded by script; without them the
    chapter defines no example and says what to do. ``tools/compare.py``
    runs the scripts with ``runpy``: the ``SystemExit`` ends the comparison
    of this book with status 0 and without writing a report."""
    missing = [n for n in hie_data.missing() if n in names]
    if missing:
        print(f"Skipped: {', '.join(missing)} not in {hie_data.CACHE}.\n")
        print(hie_data.HOWTO)
        raise SystemExit(0)


def f32(x):
    """A variable created by ``generate`` without ``double``: Stata stores it as
    float. Returns an array, so that assigning it never realigns an index."""
    return np.asarray(x, dtype=float).astype(np.float32).astype(float)


def prep(d: pd.DataFrame) -> pd.DataFrame:
    """``gen lexptot = ln(1+exptot)``, ``gen lnland = ln(1+hhland/100)``,
    ``gen vill = thanaid*10+villid`` (Stata floats)."""
    d = d.copy()
    for c in d.columns:
        if d[c].dtype != float:
            d[c] = d[c].astype(float)
    # Stata computes in double from the float-stored data and stores the result as float
    d["lexptot"] = f32(np.log(1 + d["exptot"].to_numpy(float)))
    d["lnland"] = f32(np.log(1 + d["hhland"].to_numpy(float) / 100))
    d["vill"] = f32(d["thanaid"] * 10 + d["villid"])
    return d


@dataclass
class Fit:
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None


def scalars(**values) -> Fit:
    """Several numbers as one example: term name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def ttest_fit(t) -> Fit:
    """An ``sp.ttest`` result as ``pttest`` writes it: the difference, its
    standard error, t and the degrees of freedom."""
    return scalars(diff=t.estimate, se=t.se, t=t.statistic, df=t.df)


def order(model, terms) -> Fit:
    """``model``'s coefficients with ``terms`` first, in Stata's order."""
    params = pd.Series(model.params, dtype=float)
    se = pd.Series(model.std_errors, dtype=float).reindex(params.index)
    missing = [t for t in terms if t not in params.index]
    if missing:
        raise KeyError(missing)
    idx = list(terms) + [t for t in params.index if t not in terms]
    nobs = getattr(model, "nobs", None)
    return Fit(params[idx], se[idx], None if nobs is None else int(nobs))


def boot_counts(n: int, reps: int, seed: int, name: str) -> np.ndarray:
    """``reps`` bootstrap resamples of ``n`` rows (multinomial counts, shape
    reps × n), drawn with NumPy's ``default_rng(seed)``. They are also written to
    ``<cache>/csv/<name>.csv`` (columns rep, row, count; ``row`` is the position
    of the observation in the estimation sample, in file order), which the
    Stata reference reads: both programs then run on the same resamples and
    the bootstrap standard errors are compared exactly. Only counts are
    written, no data."""
    rng = np.random.default_rng(seed)
    counts = np.stack([np.bincount(rng.integers(0, n, n), minlength=n) for _ in range(reps)])
    out = hie_data.CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    rep, row = np.nonzero(counts)
    pd.DataFrame({"rep": rep + 1, "row": row + 1, "count": counts[rep, row]}).to_csv(
        out / f"{name}.csv", index=False)
    return counts

