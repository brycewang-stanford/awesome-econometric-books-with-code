"""Put StatsPAI's results in the shape of the Stata export (Paccagnini book).

``tools/compare.py`` compares an example term by term, by position, when it
has ``params`` and ``std_errors``. The helpers below put results that are not
single models in the order the do-files write them (``pnum``, ``pex``,
``pmatrix``).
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


def ols_fit(r, names=None) -> Fit:
    """An ``sp.regress`` fit with its regressors in formula order and the constant last."""
    p, s = r.params, r.std_errors
    names = names or [k for k in p.index if k != "Intercept"]
    keys = names + (["Intercept"] if "Intercept" in p.index else [])
    idx = [k.replace(".", "_") for k in names] + (["const"] if "Intercept" in p.index else [])
    return Fit(pd.Series(p[keys].to_numpy(float), index=idx), pd.Series(s[keys].to_numpy(float), index=idx),
               nobs=int(r.nobs) if hasattr(r, "nobs") else None)


def arima_fit(r, exog=()) -> Fit:
    """ARIMA estimates in the order of Stata's e(b): regressors, AR, MA, sigma; the mean last."""
    p, s = r.params, r.std_errors
    arma = [k for k in p.index if k.startswith("ar.L")] + [k for k in p.index if k.startswith("ma.L")]
    sig = float(np.sqrt(p["sigma2"]))
    names = list(exog) + arma + ["sig"] + (["const"] if "const" in p.index else [])
    b = [p[k] for k in exog] + [p[k] for k in arma] + [sig] + ([p["const"]] if "const" in p.index else [])
    se = ([s[k] for k in exog] + [s[k] for k in arma] + [s["sigma2"] / (2 * sig)]
          + ([s["const"]] if "const" in p.index else []))
    return Fit(pd.Series(b, index=names), pd.Series(se, index=names), nobs=int(r.n))


def eq_fit(v, eq) -> Fit:
    """One equation of an ``sp.var`` fit in Stata's order: L1..Lp of each variable, then _cons."""
    names = [f"L{l}.{x}" for x in v.var_names for l in range(1, v.lags + 1)]
    keys = [f"{eq}:{n}" for n in names] + [f"{eq}:_cons"]
    return Fit(pd.Series(v.params[keys].to_numpy(), index=names + ["const"]),
               pd.Series(v.std_errors[keys].to_numpy(), index=names + ["const"]), nobs=int(v.n_obs))


def matrix_fit(m, prefix="r") -> Fit:
    """Every cell of a matrix, row by row, as ``pmatrix`` writes it (terms r<i>c<j>)."""
    m = np.asarray(m, float)
    idx = [f"{prefix}{i + 1}c{j + 1}" for i in range(m.shape[0]) for j in range(m.shape[1])]
    return Fit(pd.Series(m.ravel(), index=idx), pd.Series(0.0, index=idx))


def vec_fit(x, prefix="v") -> Fit:
    x = np.asarray(x, float).ravel()
    idx = [f"{prefix}{i + 1}" for i in range(len(x))]
    return Fit(pd.Series(x, index=idx), pd.Series(0.0, index=idx))


def jb(x) -> dict:
    """Skewness, kurtosis (population moments, as Stata's ``summarize, detail``) and Jarque-Bera."""
    x = np.asarray(x, float)
    x = x[~np.isnan(x)]
    e = x - x.mean()
    m2, m3, m4 = (e ** 2).mean(), (e ** 3).mean(), (e ** 4).mean()
    s, k = m3 / m2 ** 1.5, m4 / m2 ** 2
    return {"skew": s, "kurt": k, "jb": len(x) / 6 * (s ** 2 + (k - 3) ** 2 / 4)}
