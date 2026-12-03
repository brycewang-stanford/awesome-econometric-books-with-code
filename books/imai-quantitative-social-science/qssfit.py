"""Put results in the shape of the Stata export for ``tools/compare.py``.

``tools/compare.py`` compares an example term by term when it has
``params`` and ``std_errors``. Most numbers in this book are not regression
coefficients but means, proportions, quantiles and test statistics, so the
helpers below wrap them, in the order the book-local Stata helpers
(``stata/pnum.ado``, ``stata/psumr.ado``) write them:

* ``scalars(name=value, ...)``: several named numbers, no standard errors
  (``pnum``);
* ``rsumm(data, vars)``: R's ``summary()`` of each variable (minimum, first
  quartile, median, mean, third quartile, maximum; R's type-7 quantiles),
  plus the standard deviation as the "standard error" of the mean and N
  (``psumr``);
* ``test(result)``: a ``sp.ttest`` / ``sp.prtest`` result, its estimate,
  standard error, statistic, degrees of freedom, p-value and confidence
  interval.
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


def series(values, prefix: str) -> Fit:
    """A vector of numbers as one example, terms ``<prefix>1, <prefix>2, ...``."""
    v = np.asarray(values, dtype=float)
    idx = [f"{prefix}{j}" for j in range(1, len(v) + 1)]
    return Fit(pd.Series(v, index=idx), pd.Series(0.0, index=idx))


def rsumm(data: pd.DataFrame, variables) -> Fit:
    """R's ``summary()`` through ``sp.sumstats`` with R's (type-7) quantiles."""
    import statspai as sp

    s = sp.sumstats(data, vars=list(variables), output="numeric", percentile_method="linear",
                    stats=["n", "mean", "sd", "min", "p25", "median", "p75", "max"])
    b, se = {}, {}
    for v in variables:
        r = s.loc[v]
        for k, val in (("min", r["Min"]), ("q1", r["P25"]), ("med", r["Median"]),
                       ("mean", r["Mean"]), ("q3", r["P75"]), ("max", r["Max"]), ("N", r["N"])):
            b[f"{k}_{v}"], se[f"{k}_{v}"] = float(val), 0.0
        se[f"mean_{v}"] = float(r["Std. Dev."])
    return Fit(pd.Series(b), pd.Series(se))


def test(res) -> Fit:
    """A ``sp.ttest`` / ``sp.prtest`` result: estimate (se), statistic, df, p, CI."""
    lo, hi = res.ci
    b = {"est": res.estimate, "stat": res.statistic, "p": res.pvalue, "lo": lo, "hi": hi}
    if np.isfinite(res.df):
        b["df"] = res.df
    b = pd.Series({k: float(v) for k, v in b.items()})
    se = pd.Series(0.0, index=b.index)
    se["est"] = float(res.se)
    return Fit(b, se)


def q7(x, p: float) -> float:
    """R's default quantile (type 7), as ``quantile(x, p)``; missing values dropped."""
    x = np.sort(np.asarray(pd.Series(x).dropna(), dtype=float))
    h = (len(x) - 1) * p
    lo = int(np.floor(h))
    if lo + 1 >= len(x):
        return float(x[-1])
    return float(x[lo] + (h - lo) * (x[lo + 1] - x[lo]))


def gmeans(data: pd.DataFrame, y: str, by: str) -> Fit:
    """R's ``tapply(y, by, mean)`` through ``sp.sumstats(by=)``: per level of
    ``by`` (sorted), the mean (sd as its "standard error") and N, terms
    ``m1, n1, m2, n2, ...`` (``pgm``). Missing values of ``y`` are dropped."""
    import statspai as sp

    s = sp.sumstats(data, vars=[y], by=by, stats=["n", "mean", "sd"], output="numeric")
    b, se = {}, {}
    for j, lev in enumerate(sorted(data[by].dropna().unique()), 1):
        b[f"m{j}"], se[f"m{j}"] = float(s.loc[y, (lev, "Mean")]), float(s.loc[y, (lev, "Std. Dev.")])
        b[f"n{j}"], se[f"n{j}"] = float(s.loc[y, (lev, "N")]), 0.0
    return Fit(pd.Series(b), pd.Series(se))


def props(data: pd.DataFrame, row: str, col: str | None = None, missing: bool = False) -> Fit:
    """R's ``prop.table(table(row, col))`` through ``sp.tab``: the joint
    proportions in row-major order, terms ``p1, p2, ...`` (``ptab``). With
    ``missing=True`` a missing value is a category of its own, last (R's
    ``exclude = NULL``), and pandas counts it directly."""
    import statspai as sp

    if missing:
        d = data[[row] + ([col] if col else [])]
        d = d.astype(object).where(d.notna(), "NA")
        ct = pd.crosstab(d[row], d[col]) if col else d[row].value_counts().to_frame()
        order_r = sorted(v for v in ct.index if v != "NA") + (["NA"] if "NA" in ct.index else [])
        ct = ct.loc[order_r]
        if col:
            order_c = sorted(v for v in ct.columns if v != "NA") + (["NA"] if "NA" in ct.columns else [])
            ct = ct[order_c]
        p = ct.to_numpy(float).ravel() / ct.to_numpy(float).sum()
    else:
        ct = sp.tab(data, row, col, output="dataframe", test=False, margins=False)
        if col is None:  # one-way: Freq, Percent, Cum. and a Total row
            ct = ct.loc[ct.index != "Total", ["Freq"]]
        p = ct.to_numpy(float).ravel() / ct.to_numpy(float).sum()
    return series(p, "p")
