"""Put StatsPAI's results in the shape of the Stata export (Cryer and Chan).

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``, matching terms by position (the constant apart). The
helpers below wrap the results that are not models, in the order the
book-local Stata helpers (``stata/*.ado``) write them. Adapted from the
Shumway and Stoffer port (``books/shumway-stoffer-time-series/ssfit.py``).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd
from scipy.stats import norm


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


def arima_fit(r, exog=(), lost: int = 0, variance: bool = False) -> Fit:
    """ARIMA estimates in the order of Stata's e(b): regressors, AR, MA,
    seasonal AR, seasonal MA, sigma; the constant last. ``lost`` is the
    number of observations differencing removes (Stata's e(N) counts the
    differenced series). ``variance=True`` reports sigma2 (``sig2``), as
    Stata's ``arima, condition`` does."""
    p, s = r.params, r.std_errors
    keys = list(p.index)
    arma = ([k for k in keys if k.startswith("ar.L")] + [k for k in keys if k.startswith("ma.L")]
            + [k for k in keys if k.startswith("ar.S")] + [k for k in keys if k.startswith("ma.S")])
    sig = float(np.sqrt(p["sigma2"]))
    const = next((k for k in ("const", "drift", "intercept") if k in keys), None)
    names = list(exog) + arma + ["sig2" if variance else "sig"] + (["const"] if const else [])
    b = [p[k] for k in exog] + [p[k] for k in arma] + [p["sigma2"] if variance else sig] + ([p[const]] if const else [])
    se = ([s[k] for k in exog] + [s[k] for k in arma] + [s["sigma2"] if variance else s["sigma2"] / (2 * sig)]
          + ([s[const]] if const else []))
    return Fit(pd.Series(b, index=names), pd.Series(se, index=names), nobs=int(r.n) - lost)


def forecast_fit(r, h: int, exog=None, se: bool = True) -> Fit:
    """Point forecasts f1..fh with their standard errors (from the 95% limits;
    ``se=False``: zeros, for comparing the point forecasts only)."""
    fc = r.forecast(h) if exog is None else r.forecast(h, exog=exog)
    z = norm.ppf(0.975)
    idx = [f"f{j}" for j in range(1, h + 1)]
    s = ((fc["upper"] - fc["forecast"]) / z).to_numpy(float) if se else np.zeros(h)
    return Fit(pd.Series(fc["forecast"].to_numpy(float), index=idx), pd.Series(s, index=idx))


def yule_walker(x, p: int) -> Fit:
    """R's ``ar(x, order.max=p, AIC=FALSE, method="yw")``, ``sp.ar_yw``: the
    coefficients ar1..arp and ``var.pred = c0 prod(1 - pacf^2) n / (n - p - 1)``."""
    import statspai as sp

    r = sp.ar_yw(np.asarray(x, float), order_max=p, aic=False)
    return join(vector("ar", r.params.to_numpy()), scalars(var_pred=r.var_pred))


def lb_fit(x, lags, model_df: int = 0) -> Fit:
    """Ljung-Box Q statistics (q<k>) and p-values (p<k>) of ``sp.ljungbox``."""
    import statspai as sp

    t = sp.ljungbox(np.asarray(x, float), lags=list(lags), model_df=model_df)
    vals = {}
    for k in t.index:
        vals[f"q{k}"] = t.loc[k, "statistic"]
        vals[f"p{k}"] = t.loc[k, "p_value"]
    return scalars(**vals)


def spec_fit(r, scale: float = 1.0, df: bool = True) -> Fit:
    """A spectrum estimate ``scale * spectrum`` at its frequencies, then its df."""
    f = vector("s", r.table["spectrum"].to_numpy() * scale)
    return join(f, scalars(df=r.df)) if df else f


def arch_fit(r, exog=()) -> Fit:
    """An ``sp.garch`` result in the order of ``stata/parch.ado``: the
    regressors of the mean (``exog``) and its constant (``_cons``), the AR
    terms of the disturbance (``ARMA_ar<k>``), then ``ARCH_arch<k>``,
    ``ARCH_garch<k>`` and the variance constant (``_cons`` when the model has
    no mean equation, as Stata's first equation is then ARCH; otherwise
    ``ARCH_cons``)."""
    p, s = r.params, r.std_errors
    out = [(k, p[k], s[k]) for k in exog]
    if "mu" in p.index:
        out.append(("_cons", p["mu"], s["mu"]))
    out += [(f"ARMA_ar{k[3:-1]}", p[k], s[k]) for k in p.index if k.startswith("ar[")]
    out += [(f"ARCH_arch{k[6:-1]}", p[k], s[k]) for k in p.index if k.startswith("alpha[")]
    out += [(f"ARCH_garch{k[5:-1]}", p[k], s[k]) for k in p.index if k.startswith("beta[")]
    mean_eq = "mu" in p.index or len(exog) > 0
    out.append(("ARCH_cons" if mean_eq else "_cons", p["omega"], s["omega"]))
    names = [o[0] for o in out]
    return Fit(pd.Series([float(o[1]) for o in out], index=names),
               pd.Series([float(o[2]) for o in out], index=names), nobs=int(r.n))


def moments(x) -> Fit:
    """TSA's skewness and (excess) kurtosis, moment estimates with divisor n,
    and the Jarque-Bera statistic n (s^2/6 + k^2/24)."""
    x = np.asarray(x, float)
    d = x - x.mean()
    m2 = np.mean(d**2)
    sk = np.mean(d**3) / m2**1.5
    ku = np.mean(d**4) / m2**2 - 3
    return scalars(skewness=sk, kurtosis=ku, jb=len(x) * (sk**2 / 6 + ku**2 / 24))


def boxcox_fit(r) -> Fit:
    """An ``sp.boxcox_ar`` result in the order of ``stata/pboxcox.ado``: the
    profile log likelihood on the grid (ll1..ll41), the maximising lambda,
    the 95% interval and the highest AR order searched."""
    return join(vector("ll", r.loglik.to_numpy(float)),
                scalars(mle=r.mle, ci_lo=r.ci[0], ci_hi=r.ci[1], order_max=r.order_max))
