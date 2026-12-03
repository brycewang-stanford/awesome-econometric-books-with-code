"""Put results in the shape of the Stata export for ``tools/compare.py``.

Most numbers in *Doing Economics* are not regression coefficients but means,
shares, quantiles, correlations and test statistics. The helpers below wrap
them in the order the book-local Stata helpers write them:

* ``scalars(name=value, ...)``: several named numbers (``stata/pnum.ado``);
* ``series(values, prefix)``: a vector, terms ``<prefix>1, <prefix>2, ...``;
* ``gstat(data, y, by, stat)``: a statistic of ``y`` for each group of
  ``by`` (groups sorted, rows with a missing group or ``y`` dropped), as
  ``collapse`` does it (``stata/pcol.ado``);
* ``test(result)``: a ``sp.ttest`` result, its estimate (standard error),
  statistic, p-value, confidence interval and degrees of freedom
  (``stata/ptt.ado``);
* ``q7(x, p)``: the linear-interpolation quantile of NumPy's and pandas'
  default (R's type 7; ``stata/pq7.ado``);
* ``gini_book(x)``: the Gini coefficient as the book computes it, the mean
  absolute difference over all ``n**2`` ordered pairs divided by twice the
  mean.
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


def gstat(data: pd.DataFrame, y: str, by, stat: str = "mean", prefix: str = "v") -> Fit:
    """A statistic of ``y`` per group (sorted), as Stata's ``collapse`` gives it.

    ``stat`` is a pandas aggregation name; ``count`` counts the non-missing
    values of ``y``. Groups are sorted by their keys, missing keys dropped; a group whose
    statistic is undefined (the standard deviation of one value) is left out."""
    by = [by] if isinstance(by, str) else list(by)
    d = data.dropna(subset=by + [y])
    g = d.groupby(by, observed=True, sort=True)[y].agg(stat).dropna()
    return series(g.to_numpy(), prefix)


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


def q7(x, p: float) -> float:
    """The linear-interpolation quantile (``np.quantile``'s default); missing values dropped."""
    x = np.sort(np.asarray(pd.Series(x).dropna(), dtype=float))
    h = (len(x) - 1) * p
    lo = int(np.floor(h))
    if lo + 1 >= len(x):
        return float(x[-1])
    return float(x[lo] + (h - lo) * (x[lo + 1] - x[lo]))


def gini_book(x) -> float:
    """The book's Gini: sum over all ordered pairs |x_i - x_j| / (2 n**2 mean)."""
    x = np.asarray(x, dtype=float)
    n = len(x)
    return float(np.abs(x[:, None] - x[None, :]).sum() / (2 * n * n * x.mean()))
