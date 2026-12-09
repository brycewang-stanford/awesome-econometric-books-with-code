"""Put StatsPAI's results in the shape of the Stata export (Tsay, *Analysis of
Financial Time Series*, 3rd ed.).

``tools/compare.py`` compares an example term by term (by position, the
constant ``_cons`` apart) when it has ``params`` and ``std_errors``. The
helpers below name and order StatsPAI's estimates as the book-local Stata
helpers in ``stata/`` write them:

* ``arima_fit``: ``sp.arima`` as ``parima`` exports ``arima`` (regressors,
  ``_cons``, AR, MA, seasonal AR, seasonal MA, then ``sig`` = sigma, whose
  standard error comes from that of sigma^2 by the delta method);
* ``arch_fit``: ``sp.garch`` as ``parch`` exports ``arch`` (Stata's order;
  the degrees of freedom of the t distribution as ``ln(nu - 2)``);
* ``gjr_fit``: ``sp.garch(model="gjr")`` as ``pgjr`` exports it;
* ``summ``: ``sp.sumstats`` as ``psumd`` exports ``summarize, detail``;
* ``scalars``: several plain numbers as one example;
* ``eq_fit``, ``varsoc_fit``, ``vec_eq``, ``vec_beta``, ``johansen_fit``,
  ``pca_fit``: VAR, VEC, Johansen and PCA results as ``stata/pvar.ado``,
  ``pvarsoc``, ``pbeta``, ``pvecrank`` and ``ppca`` export them.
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


def arima_fit(r) -> Fit:
    """An ``sp.arima`` result in ``parima``'s order and names. N is
    ``n_used`` (StatsPAI 1.48.0): the observations left after differencing,
    Stata's ``e(N)``."""
    p, s = r.params, r.std_errors
    exog = [k for k in p.index if k in (r.exog_names or [])]
    groups = [
        ([k for k in p.index if k.startswith("ar.L")], "ar"),
        ([k for k in p.index if k.startswith("ma.L")], "ma"),
        ([k for k in p.index if k.startswith("ar.S.L")], "sar"),
        ([k for k in p.index if k.startswith("ma.S.L")], "sma"),
    ]
    keys, names = list(exog), list(exog)
    if "const" in p.index:
        keys.append("const"); names.append("_cons")
    for ks, prefix in groups:
        keys += ks
        names += [prefix + k.rsplit("L", 1)[1] for k in ks]
    b = [float(p[k]) for k in keys]
    se = [float(s[k]) for k in keys]
    sig = float(np.sqrt(p["sigma2"]))
    b.append(sig)
    se.append(float(s["sigma2"]) / (2 * sig))
    names.append("sig")
    return Fit(pd.Series(b, index=names), pd.Series(se, index=names), nobs=int(getattr(r, "n_used", r.n)))


def arch_fit(r) -> Fit:
    """An ``sp.garch`` result in Stata's order: mean (``_cons``), ARCHM,
    ARMA, then ARCH (``arch``, ``egarch``-type terms, ``garch``, ``_cons``),
    then ``lndfm2``. Parameters held at given values (``fixed=``, Stata's
    ``constraint`` or ``distribution(t 5)``) are left out, as ``parch``
    leaves out the omitted ones."""
    p, s = r.params, r.std_errors
    fixed = set(getattr(r, "fixed", None) or ())
    p, s = p.drop(list(fixed & set(p.index))), s.drop(list(fixed & set(s.index)))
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
    if "omega" in p.index:
        out.append(("ARCH_cons", p["omega"], s["omega"]))
    if "nu" in p.index:
        nu, snu = float(p["nu"]), float(s["nu"])
        out.append(("lndfm2_cons", np.log(nu - 2), snu / (nu - 2)))
    names = [o[0] for o in out]
    return Fit(pd.Series([float(o[1]) for o in out], index=names),
               pd.Series([float(o[2]) for o in out], index=names), nobs=int(r.n))


def gjr_fit(r) -> Fit:
    p, s = r.params, r.std_errors
    keys = ["mu", "omega", "alpha[1]", "gamma[1]", "beta[1]"]
    names = ["_cons", "omega", "alpha1", "gamma1", "beta1"]
    return Fit(pd.Series(p[keys].to_numpy(float), index=names),
               pd.Series(s[keys].to_numpy(float), index=names), nobs=int(r.n))


def summ(data: pd.DataFrame, variables) -> Fit:
    """``sp.sumstats`` as ``psumd`` exports ``summarize, detail``: per
    variable N, mean (sd), variance, skewness, kurtosis, min, max."""
    import statspai as sp

    s = sp.sumstats(data, vars=list(variables), output="numeric",
                    stats=["n", "mean", "sd", "variance", "skewness", "kurtosis", "min", "max"])
    b, se = {}, {}
    for v in variables:
        r = s.loc[v]
        for k, col in (("N", "N"), ("mean", "Mean"), ("var", "Variance"), ("skew", "Skewness"),
                       ("kurt", "Kurtosis"), ("min", "Min"), ("max", "Max")):
            b[f"{k}_{v}"], se[f"{k}_{v}"] = float(r[col]), 0.0
        se[f"mean_{v}"] = float(r["Std. Dev."])
    return Fit(pd.Series(b), pd.Series(se))


def ttest_fit(r) -> Fit:
    """An ``sp.ttest`` result: mean (se), t, p, as ``pnum`` exports ``ttest``."""
    return scalars(mean=r.estimate, se=r.se, t=r.statistic, p=r.pvalue)


def lb(x, lags, model_df=None) -> Fit:
    """Ljung-Box Q and its p-value at each lag in ``lags`` (``wntestq``)."""
    import statspai as sp

    out = {}
    for k in np.atleast_1d(lags):
        t = sp.ljungbox(np.asarray(x, float), lags=int(k), model_df=model_df)
        out[f"Q{k}"] = float(t["statistic"].iloc[0])
        out[f"p{k}"] = float(t["p_value"].iloc[0])
    return scalars(**out)


def fcast_fit(fc, alpha: float = 0.05) -> Fit:
    """An ``sp.arima(...).forecast(h)`` table as forecasts (``f1``, ...)
    with their standard errors, as ``pnum`` exports ``predict ..., y`` and
    ``mse`` with ``dynamic()``."""
    from scipy.stats import norm

    z = norm.ppf(1 - alpha / 2)
    names = [f"f{j}" for j in range(1, len(fc) + 1)]
    return Fit(pd.Series(fc["forecast"].to_numpy(float), index=names),
               pd.Series(((fc["upper"] - fc["forecast"]) / z).to_numpy(float), index=names))


# Multivariate helpers, from books/tsay-multivariate-time-series/mtsfit.py


def eq_fit(v, eq: str, exog=()) -> Fit:
    """Equation ``eq`` of an ``sp.var`` fit in the order of Stata's ``e(b)``:
    L1..Lp of each variable (variable by variable), the exogenous variables,
    then the constant."""
    names = [f"L{l}.{x}" for x in v.var_names for l in range(1, v.lags + 1)] + list(exog)
    keys = [f"{eq}:{n}" for n in names] + [f"{eq}:_cons"]
    return Fit(pd.Series(v.params[keys].to_numpy(), index=names + ["const"]),
               pd.Series(v.std_errors[keys].to_numpy(), index=names + ["const"]), nobs=int(v.n_obs))


def varsoc_fit(soc: pd.DataFrame) -> Fit:
    """The table of ``sp.varsoc`` as ``stata/pvarsoc.ado`` exports ``varsoc``."""
    out = {}
    for lag in soc.index:
        out[f"LL_{lag}"] = soc.loc[lag, "LL"]
        if lag > 0:
            out[f"LR_{lag}"] = soc.loc[lag, "LR"]
            out[f"p_{lag}"] = soc.loc[lag, "p"]
        for c in ("FPE", "AIC", "HQIC", "SBIC"):
            out[f"{c}_{lag}"] = soc.loc[lag, c]
    return scalars(**out)


def matrix_fit(m, prefix: str = "") -> Fit:
    """Every cell of a matrix, row by row, as terms ``<prefix>r<i>c<j>``."""
    a = np.asarray(m, dtype=float)
    return scalars(**{f"{prefix}r{i + 1}c{j + 1}": a[i, j]
                      for i in range(a.shape[0]) for j in range(a.shape[1])})


def sign_fix(vectors) -> np.ndarray:
    """Eigenvectors (columns) with the sign that makes the largest element in
    absolute value positive: eigenvectors are defined up to sign, and R,
    Stata and StatsPAI choose different signs."""
    v = np.asarray(vectors, dtype=float).copy()
    for j in range(v.shape[1]):
        i = int(np.argmax(np.abs(v[:, j])))
        if v[i, j] < 0:
            v[:, j] = -v[:, j]
    return v


def vec_eq(v, eq: str) -> Fit:
    """One equation of an ``sp.vec`` fit in Stata's order: L._ce*, then the
    lagged differences variable by variable, then _trend and _cons."""
    t = v.coefs[eq]
    ce = [k for k in t.index if k.startswith("L._ce")]
    diffs = [k for x in v.var_names for k in t.index if k.endswith(f"D.{x}")]

    def lag(k):  # "LD.x" -> 1, "L2D.x" -> 2
        return int(k.split("D.")[0][1:] or 1)

    names = ce + sorted(diffs, key=lambda k: (v.var_names.index(k.split(".")[1]), lag(k)))
    names += [k for k in ("_trend",) if k in t.index]
    keys = names + [k for k in ("_cons",) if k in t.index]
    idx = names + ["const"] * (len(keys) - len(names))
    return Fit(pd.Series(t.coef[keys].to_numpy(), index=idx), pd.Series(t.se[keys].to_numpy(), index=idx),
               nobs=int(v.n_obs))


def vec_beta(v) -> Fit:
    """The free elements of the cointegrating vectors, as Stata's ``e(beta)``
    lists them (``stata/pbeta.ado``)."""
    b, s = v.beta, v.beta_se
    keys = [(ce, r) for ce in b.columns for r in b.index if np.isfinite(s.loc[r, ce]) and s.loc[r, ce] > 0]
    idx = [f"{ce}_{r}" for ce, r in keys]
    return Fit(pd.Series([b.loc[r, ce] for ce, r in keys], index=idx),
               pd.Series([s.loc[r, ce] for ce, r in keys], index=idx), nobs=int(v.n_obs))


def johansen_fit(trace, maxeig) -> Fit:
    """Eigenvalues, trace and maximum-eigenvalue statistics of two
    ``sp.johansen`` results (``stata/pvecrank.ado``)."""
    out = {f"lambda{i + 1}": e for i, e in enumerate(trace.eigenvalues)}
    out.update({f"trace{r}": s for r, s in enumerate(trace.test_stats)})
    out.update({f"max{r}": s for r, s in enumerate(maxeig.test_stats)})
    return scalars(**out)


def pca_fit(r, ncols=None) -> Fit:
    """``sp.pca``: eigenvalues ``ev<j>``, proportions ``prop<j>`` and the
    sign-fixed eigenvectors ``r<i>c<j>``, as ``stata/ppca.ado`` exports
    ``pca``."""
    ev = r.eigenvalues
    nc = ncols or len(ev)
    out = {f"ev{j + 1}": ev.iloc[j]["eigenvalue"] for j in range(len(ev))}
    out |= {f"prop{j + 1}": ev.iloc[j]["proportion"] for j in range(len(ev))}
    L = sign_fix(np.asarray(r.loadings, dtype=float)[:, :nc])
    out |= {f"r{i + 1}c{j + 1}": L[i, j] for i in range(L.shape[0]) for j in range(nc)}
    return scalars(**out)
