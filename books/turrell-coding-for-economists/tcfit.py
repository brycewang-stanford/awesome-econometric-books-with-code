"""Put results in the shape of the Stata export for ``tools/compare.py``.

Many numbers in *Coding for Economists* are test statistics, frequencies or
penalised-regression coefficients rather than regression tables. The helpers
below wrap them in the order the book-local Stata helpers write them:

* ``scalars(name=value, ...)``: several named numbers (``stata/pnum.ado``);
* ``series(values, prefix)``: a vector, terms ``<prefix>1, <prefix>2, ...``
  (``stata/pmat.ado`` for a matrix, ``stata/pvar.ado`` for a variable);
* ``test(result)``: a ``sp.ttest`` result, its estimate (standard error),
  statistic, p-value, confidence interval and degrees of freedom
  (``stata/ptt.ado``);
* ``model(result, order, nobs)``: a fitted model with its terms put in the
  order Stata lists them (``compare.py`` matches terms by position);
* ``coefs(params)``: coefficients only, with zero standard errors, for
  estimators that report no standard errors (the lasso) or whose standard
  errors are zero by construction.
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


def scalars(**values) -> Fit:
    """Several numbers as one example: term name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def series(values, prefix: str = "v") -> Fit:
    """A vector of numbers as one example, terms ``<prefix>1, <prefix>2, ...``."""
    v = np.asarray(values, dtype=float).ravel()
    idx = [f"{prefix}{j}" for j in range(1, len(v) + 1)]
    return Fit(pd.Series(v, index=idx), pd.Series(0.0, index=idx))


def test(res) -> Fit:
    """A ``sp.ttest`` result: estimate (se), statistic, p, CI, df."""
    lo, hi = res.ci
    b = {"est": res.estimate, "stat": res.statistic, "p": res.pvalue, "lo": lo, "hi": hi}
    if np.isfinite(res.df):
        b["df"] = res.df
    b = pd.Series({k: float(v) for k, v in b.items()})
    se = pd.Series(0.0, index=b.index)
    se["est"] = float(res.se)
    return Fit(b, se)


def model(res, order=None, nobs=None) -> Fit:
    """A fitted model, its terms reordered to Stata's order (constant kept)."""
    b = pd.Series(res.params, dtype=float)
    se = pd.Series(res.std_errors, dtype=float).reindex(b.index)
    if order is not None:
        b, se = b[list(order)], se[list(order)]
    n = nobs if nobs is not None else getattr(res, "nobs", None)
    return Fit(b, se, None if n is None else int(n))


def coefs(params, nobs=None) -> Fit:
    """Coefficients only (standard errors set to zero on both sides)."""
    b = pd.Series(params, dtype=float)
    return Fit(b, pd.Series(0.0, index=b.index), nobs)
