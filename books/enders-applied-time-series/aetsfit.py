"""Put StatsPAI's results in the shape of the Stata export (Enders book).

``tools/compare.py`` compares an example term by term (by position, the
constant ``_cons`` apart) when it has ``params`` and ``std_errors``. The
helpers below name and order the estimates as the book-local Stata helpers
in ``stata/`` write them:

* ``arima_fit``: ``sp.arima`` as ``parima`` exports ``arima`` (regressors,
  ``_cons``, AR, MA, seasonal AR, seasonal MA, then ``sig`` = sigma, whose
  standard error comes from that of sigma^2 by the delta method);
* ``sm_fit``: the same for a statsmodels ``SARIMAX`` fit, the stand-in for
  subset ARMA models (lags 1, 2 and 7 only), which ``sp.arima`` 1.47 cannot fit;
* ``arch_fit``: ``sp.garch`` as ``parch`` exports ``arch``;
* ``scalars``: several plain numbers as one example;
* ``lb``: Ljung-Box Q statistics and p-values (``wntestq``);
* ``lagged``: a frame with lags of a column, the regressors of RATS's
  ``x{1 to p}``.
"""

from __future__ import annotations

import warnings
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


def arima_fit(r, nobs: Optional[int] = None) -> Fit:
    """An ``sp.arima`` result in ``parima``'s order and names, with the log likelihood as ``ll``."""
    p, s = r.params, r.std_errors
    exog = [k for k in p.index if k in (r.exog_names or [])]
    groups = [
        ([k for k in p.index if k.startswith("ar.L")], "ar"),
        ([k for k in p.index if k.startswith("ma.L")], "ma"),
        ([k for k in p.index if k.startswith("ar.S.L")], "sar"),
        ([k for k in p.index if k.startswith("ma.S.L")], "sma"),
    ]
    keys, names = list(exog), list(exog)
    for c in ("const", "drift"):
        if c in p.index:
            keys.append(c); names.append("_cons")
    for ks, prefix in groups:
        keys += ks
        names += [prefix + k.rsplit("L", 1)[1] for k in ks]
    b = [float(p[k]) for k in keys]
    se = [float(s[k]) for k in keys]
    sig = float(np.sqrt(p["sigma2"]))
    b.append(sig); se.append(float(s["sigma2"]) / (2 * sig)); names.append("sig")
    b.append(float(r.log_likelihood)); se.append(0.0); names.append("ll")
    return Fit(pd.Series(b, index=names), pd.Series(se, index=names),
               nobs=int(r.n) if nobs is None else nobs)


def sarimax(y, ar=(), ma=(), mean=True, exog=None, exog_names=()):
    """Exact ML of an ARMA model with subset lags (``ar=[1, 2, 7]``), the mean
    as a regressor, observed-information standard errors (statsmodels)."""
    from statsmodels.tools.sm_exceptions import ConvergenceWarning
    from statsmodels.tsa.statespace.sarimax import SARIMAX

    y = np.asarray(y, float)
    cols, names = [], []
    if exog is not None:
        cols.append(np.asarray(exog, float).reshape(len(y), -1)); names += list(exog_names)
    if mean:
        cols.append(np.ones((len(y), 1))); names.append("const")
    X = pd.DataFrame(np.column_stack(cols), columns=names) if cols else None
    m = SARIMAX(pd.Series(y), exog=X, order=(list(ar) or 0, 0, list(ma) or 0), trend="n")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ConvergenceWarning)
        warnings.simplefilter("ignore", UserWarning)
        r = m.fit(disp=False, method="lbfgs", maxiter=2000, cov_type="none")
        return m.fit(start_params=r.params, disp=False, method="bfgs", gtol=1e-12, maxiter=2000,
                     cov_type="approx")


def sm_fit(res, exog_names=()) -> Fit:
    """A statsmodels ``SARIMAX`` result in ``parima``'s order and names."""
    p, s = res.params, res.bse
    keys, names = list(exog_names), list(exog_names)
    if "const" in p.index:
        keys.append("const"); names.append("_cons")
    for prefix, pre in (("ar.L", "ar"), ("ma.L", "ma")):
        for k in p.index:
            if k.startswith(prefix):
                keys.append(k); names.append(pre + k.rsplit("L", 1)[1])
    b = [float(p[k]) for k in keys]
    se = [float(s[k]) for k in keys]
    sig = float(np.sqrt(p["sigma2"]))
    b.append(sig); se.append(float(s["sigma2"]) / (2 * sig)); names.append("sig")
    b.append(float(res.llf)); se.append(0.0); names.append("ll")
    return Fit(pd.Series(b, index=names), pd.Series(se, index=names), nobs=int(res.nobs))


def arch_fit(r) -> Fit:
    """An ``sp.garch`` result in Stata's order: mean (``_cons``), ARCHM,
    ARMA, then ARCH (``arch``/``tarch``/``earch`` terms, ``garch``, ``_cons``),
    then ``lndfm2`` and the log likelihood ``ll``."""
    p, s = r.params, r.std_errors
    out = []
    if "mu" in p.index:
        out.append(("_cons", p["mu"], s["mu"]))
    if "archm" in p.index:
        out.append(("ARCHM_sigma2", p["archm"], s["archm"]))
    out += [(f"ARMA_ar{k[3:-1]}", p[k], s[k]) for k in p.index if k.startswith("ar[")]
    model = getattr(r, "model", "garch")
    if model == "egarch":
        out += [(f"ARCH_earch{k[6:-1]}", p[k], s[k]) for k in p.index if k.startswith("theta[")]
        out += [(f"ARCH_earch_a{k[6:-1]}", p[k], s[k]) for k in p.index if k.startswith("gamma[")]
        out += [(f"ARCH_egarch{k[5:-1]}", p[k], s[k]) for k in p.index if k.startswith("beta[")]
    else:
        out += [(f"ARCH_arch{k[6:-1]}", p[k], s[k]) for k in p.index if k.startswith("alpha[")]
        out += [(f"ARCH_garch{k[5:-1]}", p[k], s[k]) for k in p.index if k.startswith("beta[")]
    out.append(("ARCH_cons", p["omega"], s["omega"]))
    if "nu" in p.index:
        nu, snu = float(p["nu"]), float(s["nu"])
        out.append(("lndfm2_cons", np.log(nu - 2), snu / (nu - 2)))
    out.append(("ll", r.log_likelihood, 0.0))
    names = [o[0] for o in out]
    return Fit(pd.Series([float(o[1]) for o in out], index=names),
               pd.Series([float(o[2]) for o in out], index=names), nobs=int(r.n))


def lb(x, lags, model_df: int = 0) -> Fit:
    """Ljung-Box Q and its p-value (``lags - model_df`` degrees of freedom) at each lag."""
    import statspai as sp

    model_df = int(model_df)
    x = np.asarray(x, float)
    x = x[~np.isnan(x)]
    out = {}
    for k in np.atleast_1d(lags):
        with warnings.catch_warnings():   # no p-value when lags <= model_df
            warnings.simplefilter("ignore", UserWarning)
            t = sp.ljungbox(x, lags=int(k), model_df=model_df)
        out[f"Q{k}"] = float(t["statistic"].iloc[0])
        if k > model_df:      # no p-value without degrees of freedom
            out[f"p{k}"] = float(t["p_value"].iloc[0])
    return scalars(**out)


def corrgram_fit(x, lags: int, pac: bool = True) -> Fit:
    """Sample ACF (``ac1``, ...) and PACF (``pac1``, ...) as ``corrgram`` gives them."""
    import statspai as sp

    x = np.asarray(x, float)
    x = x[~np.isnan(x)]
    cg = sp.corrgram(pd.DataFrame({"x": x}), "x", lags=lags)
    out = {f"ac{k}": v for k, v in zip(range(1, lags + 1), cg["AC"])}
    if pac:
        out.update({f"pac{k}": v for k, v in zip(range(1, lags + 1), cg["PAC"])})
    return scalars(**out)


def lagged(s: pd.Series, lags, name: Optional[str] = None) -> pd.DataFrame:
    """Columns ``<name>_l<k>`` with the lags of ``s`` (RATS ``s{k}``)."""
    name = name or s.name
    return pd.DataFrame({f"{name}_l{k}": s.shift(k) for k in lags})


def test_fit(t) -> Fit:
    """An ``sp.test`` / Wald result as ``pnum`` exports ``test``: F (or chi2) and p."""
    return scalars(F=t["statistic"], p=t["pvalue"])


def gjr_fit(r) -> Fit:
    """``sp.garch(model="gjr")`` as ``pgjr`` exports Stata's ``arch, tarch()``:
    mean, AR terms, omega, alpha, gamma, beta, ln(nu - 2), log likelihood."""
    p, s = r.params, r.std_errors
    out = [("_cons", p["mu"], s["mu"])]
    out += [(f"ar{k[3:-1]}", p[k], s[k]) for k in p.index if k.startswith("ar[")]
    out += [("omega", p["omega"], s["omega"]), ("alpha1", p["alpha[1]"], s["alpha[1]"]),
            ("gamma1", p["gamma[1]"], s["gamma[1]"]), ("beta1", p["beta[1]"], s["beta[1]"])]
    if "nu" in p.index:
        nu, snu = float(p["nu"]), float(s["nu"])
        out.append(("lndfm2", np.log(nu - 2), snu / (nu - 2)))
    out.append(("ll", r.log_likelihood, 0.0))
    names = [o[0] for o in out]
    return Fit(pd.Series([float(o[1]) for o in out], index=names),
               pd.Series([float(o[2]) for o in out], index=names), nobs=int(r.n))


def describe(x) -> Fit:
    """N, mean (its standard error), standard deviation, skewness and kurtosis
    as ``summarize, detail`` reports them (``sp.sumstats``)."""
    import statspai as sp

    x = pd.Series(np.asarray(x, float)).dropna()
    s = sp.sumstats(pd.DataFrame({"x": x}), vars=["x"], output="numeric",
                    stats=["n", "mean", "sd", "skewness", "kurtosis", "min", "max"]).loc["x"]
    return scalars(N=s["N"], mean=s["Mean"], sd=s["Std. Dev."], skew=s["Skewness"], kurt=s["Kurtosis"],
                   min=s["Min"], max=s["Max"])
