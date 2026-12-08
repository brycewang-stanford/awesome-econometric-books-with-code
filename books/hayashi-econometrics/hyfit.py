"""Put StatsPAI's results in the shape of the Stata export (Hayashi book).

``tools/compare.py`` compares an example term by term (by position, the
constant ``_cons`` apart) when it has ``params`` and ``std_errors``. The
helpers below bundle several numbers as one example, named and ordered as
the book-local Stata helpers in ``stata/`` write them:

* ``scalars``: several plain numbers (``pnum`` in Stata);
* ``summ``: ``sp.sumstats`` as ``psum`` exports ``summarize`` (N, mean
  with the standard deviation in the s.e. column, min, max);
* ``acf_q``: ``sp.corrgram`` as ``pacq`` exports ``corrgram`` (sample
  autocorrelations and Ljung-Box Q statistics);
* ``coefs``: named coefficients and standard errors from a vector and a
  covariance matrix (``sp.gmm`` results, system estimators).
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


def summ(data: pd.DataFrame, variables) -> Fit:
    """``sp.sumstats``: per variable N, mean (s.d. in the s.e. column), min, max."""
    import statspai as sp

    s = sp.sumstats(data, vars=list(variables), output="numeric",
                    stats=["n", "mean", "sd", "min", "max"])
    b, se = {}, {}
    for v in variables:
        r = s.loc[v]
        for k, col in (("N", "N"), ("mean", "Mean"), ("min", "Min"), ("max", "Max")):
            b[f"{k}_{v}"], se[f"{k}_{v}"] = float(r[col]), 0.0
        se[f"mean_{v}"] = float(r["Std. Dev."])
    return Fit(pd.Series(b), pd.Series(se))


def acf_q(x, lags: int, q: bool = True) -> Fit:
    """``sp.corrgram``: autocorrelations ``ac1..`` (and Ljung-Box ``q1..``)."""
    import statspai as sp

    t = sp.corrgram(pd.Series(np.asarray(x, float)), lags=lags)
    b = {f"ac{j}": float(t["AC"].iloc[j - 1]) for j in range(1, lags + 1)}
    if q:
        b.update({f"q{j}": float(t["Q"].iloc[j - 1]) for j in range(1, lags + 1)})
    return scalars(**b)


def coefs(names, b, V, nobs: Optional[int] = None) -> Fit:
    """Coefficients ``b`` with standard errors from the covariance ``V``."""
    b = np.asarray(b, float)
    se = np.sqrt(np.diag(np.asarray(V, float)))
    return Fit(pd.Series(b, index=list(names)), pd.Series(se, index=list(names)), nobs=nobs)


def ssr(result) -> float:
    """Sum of squared residuals of a fitted regression (Stata ``e(rss)``)."""
    e = result.residuals
    e = e() if callable(e) else e
    return float(np.sum(np.asarray(e, float) ** 2))
