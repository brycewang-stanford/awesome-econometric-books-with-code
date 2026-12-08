"""Helpers for the Hamilton port: put results that are not models in the shape
of the Stata export (``stata/pnum.ado``, ``stata/pall.ado``), and build the
book's data windows.

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``, matching terms by name or by position (the constant apart).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd


@dataclass
class Fit:
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None

    def summary(self) -> str:
        t = pd.DataFrame({"coef": self.params, "se": self.std_errors})
        return t.to_string() + (f"\nN = {self.nobs}" if self.nobs is not None else "")

    def __repr__(self) -> str:
        return self.summary()


def scalars(**values) -> Fit:
    """Several numbers as one example: term name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def vector(prefix: str, values, start: int = 1) -> Fit:
    """A vector of numbers as terms ``<prefix><start>, <prefix><start+1>, ...``."""
    v = np.asarray(values, float).ravel()
    idx = [f"{prefix}{j}" for j in range(start, start + len(v))]
    return Fit(pd.Series(v, index=idx), pd.Series(0.0, index=idx))


def join(*fits: Fit) -> Fit:
    return Fit(pd.concat([f.params for f in fits]), pd.concat([f.std_errors for f in fits]))


def coefs(r, names=None, rename=None, nobs=None) -> Fit:
    """Estimates and standard errors of a result (``params``/``std_errors``),
    optionally a subset ``names`` in that order, renamed by ``rename``."""
    p = pd.Series(r.params, dtype=float)
    s = pd.Series(r.std_errors, dtype=float).reindex(p.index)
    if names is not None:
        p, s = p[list(names)], s[list(names)]
    if rename:
        p = p.rename(index=rename)
        s = s.rename(index=rename)
    return Fit(p, s, nobs=nobs)


def window(df: pd.DataFrame, start: float, end: float) -> pd.DataFrame:
    """R's ``window(x, start, end)`` on a series indexed by R's time."""
    t = df.index.to_numpy(float)
    return df.loc[(t >= start - 1e-9) & (t <= end + 1e-9)]


def lag(x, k: int = 1) -> np.ndarray:
    """x lagged by k periods (NaN for the first k)."""
    x = np.asarray(x, float)
    out = np.full_like(x, np.nan)
    if k > 0:
        out[k:] = x[:-k]
    elif k < 0:
        out[:k] = x[-k:]
    else:
        out = x.copy()
    return out


def dickey_fuller(fit, name, zeta=()):
    """Hamilton's Dickey-Fuller statistics from the DF regression in levels
    (RcompHam94's ``Dickey.Fuller``): T(rho - 1) [17.4.7], divided by
    1 - sum(zeta) when lagged differences enter [17.7.35], and the t
    statistic (rho - 1)/se [17.4.9]. T is the number of observations of the
    regression."""
    rho, se, T = fit.params[name], fit.std_errors[name], fit.nobs
    corr = 1 - sum(fit.params[z] for z in zeta)
    return scalars(T_rho=T * (rho - 1) / corr, t=(rho - 1) / se)
