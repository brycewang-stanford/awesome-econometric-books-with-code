"""Put StatsPAI's results in the shape of the Stata export (FPP, the Pythonic Way).

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``, matching terms by position (the constant apart). The
helpers below wrap the results that are not models, in the order the
book-local Stata helpers (``stata/*.ado``) write them. (Adapted from
``books/shumway-stoffer-time-series/ssfit.py``.)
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


def ic(r) -> Fit:
    return scalars(ll=r.log_likelihood, aic=r.aic, bic=r.bic)


def bench_fit(frame):
    """Point forecasts and 80/95% bounds of a forecast table, in the order
    pbench.ado writes them: f, l80_, u80_, l95_, u95_ (each over the horizon)."""
    parts = []
    for col, prefix in [("forecast", "f"), ("lower_80", "l80_"), ("upper_80", "u80_"),
                        ("lower_95", "l95_"), ("upper_95", "u95_")]:
        parts.append(vector(prefix, frame[col].to_numpy()))
    return join(*parts)


def ols_fit(r, names=None) -> Fit:
    """An ``sp.regress`` fit with its regressors in formula order and the constant last."""
    p, s = r.params, r.std_errors
    names = names or [k for k in p.index if k != "Intercept"]
    keys = names + (["Intercept"] if "Intercept" in p.index else [])
    idx = [k.replace(".", "_") for k in names] + (["const"] if "Intercept" in p.index else [])
    return Fit(pd.Series(p[keys].to_numpy(float), index=idx), pd.Series(s[keys].to_numpy(float), index=idx),
               nobs=int(r.nobs))


def interval_fit(pi80, pi95) -> Fit:
    """Point forecasts with 80% and 95% bounds from two ``predict(what="prediction")`` tables."""
    return join(vector("f", pi80["yhat"]), vector("l80_", pi80["lower"]), vector("u80_", pi80["upper"]),
                vector("l95_", pi95["lower"]), vector("u95_", pi95["upper"]))


def fcast_fit(r, h: int, exog=None) -> Fit:
    """ARIMA point forecasts f1..fh with their standard errors (from the 95%
    bounds) in the se column, as parfc.ado writes them."""
    from scipy.stats import norm

    fc = r.forecast(h, exog=exog) if exog is not None else r.forecast(h)
    idx = [f"f{j}" for j in range(1, h + 1)]
    se = (fc["upper"] - fc["forecast"]).to_numpy() / norm.ppf(0.975)
    return Fit(pd.Series(fc["forecast"].to_numpy(), index=idx), pd.Series(se, index=idx))


def ic_aicc(r) -> Fit:
    return scalars(ll=r.log_likelihood, aic=r.aic, aicc=r.aicc, bic=r.bic)


def lb_fit(resid, lags: int, model_df: int = 0) -> Fit:
    """Ljung-Box Q at ``lags`` of the non-missing residuals."""
    import statspai as sp

    e = np.asarray(resid, float)
    e = e[~np.isnan(e)]
    return scalars(q=sp.ljungbox(e, lags=lags, model_df=model_df)["statistic"].iloc[0])
