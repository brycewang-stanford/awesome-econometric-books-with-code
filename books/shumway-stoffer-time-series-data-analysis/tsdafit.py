"""Put StatsPAI's results in the shape of the Stata export (Shumway and Stoffer,
*Time Series: A Data Analysis Approach Using R*).

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``, matching terms by position (the constant apart). The
helpers below wrap the results that are not models, in the order the
book-local Stata helpers (``stata/*.ado``) write them. Adapted from
``books/shumway-stoffer-time-series/ssfit.py``.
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


def acf_fit(x, lags: int, pacf: bool = False) -> Fit:
    """``sp.corrgram`` autocorrelations ac1..acK (and Yule-Walker partial
    autocorrelations pac1..pacK), as ``stata/pacf.ado`` exports them."""
    import statspai as sp

    cg = sp.corrgram(np.asarray(x, float), lags=lags, pac="yw")
    f = vector("ac", cg["AC"].to_numpy())
    return join(f, vector("pac", cg["PAC"].to_numpy())) if pacf else f


def ccf_fit(x, y, lags: int) -> Fit:
    """``sp.xcorr(x, y)`` at lags -K..K (R's ``ccf(x, y)``: cor(x[t+k], y[t])),
    terms m<K>..m1, l0, p1..p<K>, as ``stata/pccf.ado`` exports them."""
    import statspai as sp

    tab = sp.xcorr(np.asarray(x, float), np.asarray(y, float), lags=lags).table
    names = [f"m{-k}" if k < 0 else (f"p{k}" if k > 0 else "l0") for k in tab.index]
    return Fit(pd.Series(tab["xcorr"].to_numpy(float), index=names), pd.Series(0.0, index=names))


def arima_fit(r, exog=(), lost: int = 0) -> Fit:
    """ARIMA estimates in the order of Stata's e(b): regressors, AR, MA,
    seasonal AR, seasonal MA, sigma; the constant (or drift) last. ``lost``
    is the number of observations differencing removes (Stata's e(N) counts
    the differenced series)."""
    p, s = r.params, r.std_errors
    keys = list(p.index)
    arma = ([k for k in keys if k.startswith("ar.L")] + [k for k in keys if k.startswith("ma.L")]
            + [k for k in keys if k.startswith("ar.S")] + [k for k in keys if k.startswith("ma.S")])
    sig = float(np.sqrt(p["sigma2"]))
    const = next((k for k in ("const", "drift", "intercept") if k in keys), None)
    names = list(exog) + arma + ["sig"] + (["const"] if const else [])
    b = [p[k] for k in exog] + [p[k] for k in arma] + [sig] + ([p[const]] if const else [])
    se = ([s[k] for k in exog] + [s[k] for k in arma] + [s["sigma2"] / (2 * sig)]
          + ([s[const]] if const else []))
    return Fit(pd.Series(b, index=names), pd.Series(se, index=names), nobs=int(r.n) - lost)


def garch_fit(r) -> Fit:
    """``sp.garch`` estimates as mu, ar#, alpha#, beta#, omega (and nu for t
    errors), the order ``stata/pgarch.ado`` writes."""
    p, s = r.params, r.std_errors
    names = (["mu"] + [k for k in p.index if k.startswith("ar[")] + [k for k in p.index if k.startswith("alpha[")]
             + [k for k in p.index if k.startswith("beta[")] + ["omega"] + (["nu"] if "nu" in p.index else []))
    out_names = (["mu"] + [f"ar{k.split('[')[1][:-1]}" for k in names if k.startswith("ar[")]
                 + [f"alpha{k.split('[')[1][:-1]}" for k in names if k.startswith("alpha[")]
                 + [f"beta{k.split('[')[1][:-1]}" for k in names if k.startswith("beta[")]
                 + ["omega"] + (["nu"] if "nu" in p.index else []))
    return Fit(pd.Series(p[names].to_numpy(), index=out_names), pd.Series(s[names].to_numpy(), index=out_names),
               nobs=int(r.n))


def spec_fit(r, xfreq: float = 1.0, df: bool = True) -> Fit:
    """``sp.periodogram`` on R's scale (divided by the series' frequency) as
    s1..sK, then its df, as ``stata/tsda_mvspec.do`` (pspec) writes them."""
    f = vector("s", r.table["spectrum"].to_numpy() / xfreq)
    return join(f, scalars(df=r.df)) if df else f


def yule_walker(x, p: int):
    """R's ``ar.yw(x, order=p)`` from ``sp.corrgram``'s autocorrelations: the
    coefficients with their asymptotic standard errors, and (mean, var.pred).
    ``ar.yw`` scales the innovation variance by n / (n - p - 1)."""
    import statspai as sp

    x = np.asarray(x, float)
    n = len(x)
    cg = sp.corrgram(x, lags=p, pac="yw")
    rho = np.r_[1.0, cg["AC"].to_numpy()]
    R = np.array([[rho[abs(i - j)] for j in range(p)] for i in range(p)])
    phi = np.linalg.solve(R, rho[1:])
    c0 = np.mean((x - x.mean()) ** 2)
    var_pred = c0 * np.prod(1 - cg["PAC"].to_numpy() ** 2) * n / (n - (p + 1))
    se = np.sqrt(np.diag(np.linalg.inv(R * c0) * var_pred / n))
    names = [f"ar{j}" for j in range(1, p + 1)]
    return Fit(pd.Series(phi, index=names), pd.Series(se, index=names)), scalars(mean=x.mean(), var_pred=var_pred)
