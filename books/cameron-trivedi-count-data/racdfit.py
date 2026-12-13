"""Put StatsPAI results in the shape of the Stata export of ``stata/``.

``tools/compare.py`` compares an example term by term when it has
``params`` and ``std_errors``. The helpers below wrap results that are not
one model, with the term names the book-local Stata helpers write:

* ``vm``: mean and variance of a variable (``pvm``);
* ``acf``: sample autocorrelations and the Ljung-Box Q (``pacf``);
* ``summ``: mean (sd), min, p25, p50, p75, max, N (``psum``);
* ``mg``: an ``sp.margins`` table, terms ``m1, m2, ...`` (``pmg``);
* ``nbfull``: ``sp.nbreg`` with its dispersion parameter, as ``pnz``
  exports ``nbreg``: ``y_x``, ..., ``/_lnalpha`` (or ``/_lndelta``);
* ``vec``: a vector of numbers (``pmeans`` and other scalar lists).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd
import statspai as sp


@dataclass
class Fit:
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None


def vec(values: dict) -> Fit:
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def vm(series) -> Fit:
    s = sp.sumstats(pd.DataFrame({"v": series}), vars=["v"], output="numeric", stats=["mean", "variance"])
    return vec({"mean": s.loc["v", "Mean"], "var": s.loc["v", "Variance"]})


def acf(series, lags: int) -> Fit:
    c = sp.corrgram(pd.Series(np.asarray(series, dtype=float)), lags=lags)
    out = {f"ac{j}": c["AC"].iloc[j - 1] for j in range(1, lags + 1)}
    out[f"q{lags}"] = c["Q"].iloc[lags - 1]
    return vec(out)


def summ(data: pd.DataFrame, variables) -> Fit:
    s = sp.sumstats(data, vars=list(variables), output="numeric", percentile_method="stata",
                    stats=["n", "mean", "sd", "min", "p25", "p50", "p75", "max"])
    b, se = {}, {}
    for v in variables:
        r = s.loc[v]
        for k, val in (("mean", r["Mean"]), ("min", r["Min"]), ("p25", r["P25"]), ("p50", r["Median"]),
                       ("p75", r["P75"]), ("max", r["Max"]), ("N", r["N"])):
            b[f"{k}_{v}"], se[f"{k}_{v}"] = float(val), 0.0
        se[f"mean_{v}"] = float(r["Std. Dev."])
    return Fit(pd.Series(b), pd.Series(se))


def mg(table: pd.DataFrame) -> Fit:
    col = next(c for c in ("margin", "dy/dx", "dydx", "estimate", "effect") if c in table.columns)
    idx = [f"m{j}" for j in range(1, len(table) + 1)]
    return Fit(pd.Series(table[col].to_numpy(dtype=float), index=idx),
               pd.Series(table["se"].to_numpy(dtype=float), index=idx))


def nbfull(m, y: str, order) -> Fit:
    """``sp.nbreg`` as ``pnz`` exports ``nbreg``: the regressors in ``order``
    (``_cons`` last), then ln(alpha) (NB2) or ln(delta) (NB1)."""
    info = m.model_info
    nb1 = info.get("dispersion_type") == "NB1"
    lab = "/_lndelta" if nb1 else "/_lnalpha"
    se_l = info["se_lndelta"] if nb1 else info["se_lnalpha"]
    names = [f"{y}_{v}" for v in order] + [lab]
    src = ["Intercept" if v == "_cons" else v for v in order]
    b = np.r_[m.params[src].to_numpy(), np.log(info["dispersion"])]
    s = np.r_[m.std_errors[src].to_numpy(), se_l]
    return Fit(pd.Series(b, index=names), pd.Series(s, index=names), nobs=int(m.nobs))


def scaled(m, order, factor) -> Fit:
    """Coefficients times ``factor`` (a number or one per term), no SEs."""
    b = m.params[order].to_numpy() * np.asarray(factor, dtype=float)
    return Fit(pd.Series(b, index=order), pd.Series(0.0, index=order))


def stata_names(x):
    """``x`` (a Series or a square DataFrame of a result) with StatsPAI's
    constant ``Intercept`` (``eq:Intercept``; from StatsPAI 1.48.0) under
    Stata's name ``_cons`` (``eq:_cons``)."""
    def one(t):
        pre, sep, last = str(t).rpartition(":")
        return f"{pre}{sep}_cons" if last == "Intercept" else t
    x = x.rename(index=one)
    return x.rename(columns=one) if isinstance(x, pd.DataFrame) else x


def relabel(m, names, src=None) -> Fit:
    """The terms ``src`` (default: all, in order) of a result, renamed ``names``."""
    src = list(m.params.index) if src is None else list(src)
    nobs = getattr(m, "nobs", None)
    if nobs is None:
        nobs = getattr(m, "n_obs", None)
    se = getattr(m, "std_errors", None)
    se = stata_names(pd.Series(getattr(m, "bse") if se is None else se, dtype=float))
    params = stata_names(pd.Series(m.params, dtype=float))
    return Fit(pd.Series(params[src].to_numpy(dtype=float), index=names),
               pd.Series(se[src].to_numpy(dtype=float), index=names),
               nobs=None if nobs is None else int(nobs))


def simfile(name: str):
    """Path of a simulated data set in the data cache (read by the do-files)."""
    from racd_data import CACHE

    CACHE.mkdir(parents=True, exist_ok=True)
    return CACHE / f"{name}.csv"


def lc(res) -> Fit:
    """One ``sp.lincom`` result, term ``est`` (Stata ``plc`` after ``lincom``)."""
    return Fit(pd.Series({"est": float(res["estimate"])}), pd.Series({"est": float(res["se"])}))
