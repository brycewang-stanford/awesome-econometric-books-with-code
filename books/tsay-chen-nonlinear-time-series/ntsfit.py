"""Put StatsPAI's results in the shape of the Stata export (Tsay and Chen book).

``tools/compare.py`` compares an example term by term (by position, the
constant ``_cons`` apart) when it has ``params`` and ``std_errors``. The
helpers below name and order StatsPAI's estimates as the book-local Stata
helpers in ``stata/`` write them:

* ``arima_fit``: ``sp.arima`` as ``parima`` exports ``arima`` (regressors,
  ``_cons``, AR, MA, seasonal AR, seasonal MA, then ``sig`` = sigma, whose
  standard error comes from that of sigma^2 by the delta method);
* ``arch_fit``: ``sp.garch`` as ``parch`` exports ``arch`` (Stata's order;
  the degrees of freedom of the t distribution as ``ln(nu - 2)``);
* ``ms_fit``: ``sp.mswitch`` as ``pms`` exports ``mswitch``: the states
  sorted by their standard deviation, per state the switching terms
  (``<term>_s<k>``), then the standard deviations (``sd_s<k>``), the
  transition probabilities ``p<i><j>`` (j < number of states) and the log
  likelihood ``ll``;
* ``lb``: Ljung-Box Q statistics and p-values (``wntestq``);
* ``scalars``: several plain numbers as one example.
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
    """An ``sp.arima`` result in ``parima``'s order and names."""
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
    return Fit(pd.Series(b, index=names), pd.Series(se, index=names), nobs=int(r.n))


def arch_fit(r) -> Fit:
    """An ``sp.garch`` result in Stata's order: mean (``_cons``), ARCH
    (``arch``, ``egarch``-type terms, ``garch``, ``_cons``), then ``lndfm2``."""
    p, s = r.params, r.std_errors
    out = []
    if "mu" in p.index:
        out.append(("_cons", p["mu"], s["mu"]))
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
    names = [o[0] for o in out]
    return Fit(pd.Series([float(o[1]) for o in out], index=names),
               pd.Series([float(o[2]) for o in out], index=names), nobs=int(r.n))


def ms_fit(r, terms, transition_se: bool = True) -> Fit:
    """An ``sp.mswitch`` result in ``pms``'s order: states sorted by their
    standard deviation (smallest first); per state the switching ``terms``
    (StatsPAI names, written ``cons`` for ``const``); then ``sd_s<k>``,
    the transition probabilities ``p<i><j>`` for j < K, and ``ll``. With
    ``transition_se=False`` the standard errors of the transition
    probabilities are left out (NaN), for a Stata run that reports none."""
    pt = r.params.set_index(["state", "term"])
    tt = r.transition_table.set_index(["from", "to"])
    states = sorted(r.params["state"].unique(), key=lambda s: pt.loc[(s, "sigma"), "estimate"])
    b, se, names = [], [], []
    for k, s in enumerate(states, 1):
        for t in terms:
            b.append(pt.loc[(s, t), "estimate"]); se.append(pt.loc[(s, t), "se"])
            names.append(("cons" if t == "const" else t.replace(".", "_")) + f"_s{k}")
    for k, s in enumerate(states, 1):
        b.append(pt.loc[(s, "sigma"), "estimate"]); se.append(pt.loc[(s, "sigma"), "se"])
        names.append(f"sd_s{k}")
    K = len(states)
    for i, si in enumerate(states, 1):
        for j, sj in enumerate(states[:-1], 1):
            b.append(tt.loc[(si, sj), "estimate"])
            v = tt.loc[(si, sj), "se"]
            se.append(np.nan if not transition_se else 0.0 if pd.isna(v) else v)
            names.append(f"p{i}{j}")
    b.append(r.log_likelihood); se.append(0.0); names.append("ll")
    return Fit(pd.Series(np.asarray(b, float), index=names),
               pd.Series(np.asarray(se, float), index=names), nobs=int(r.n_obs))


def lb(x, lags, model_df=None) -> Fit:
    """Ljung-Box Q and its p-value at each lag in ``lags`` (``wntestq``);
    with ``model_df`` the p-value uses lags - model_df degrees of freedom."""
    import statspai as sp

    out = {}
    for k in np.atleast_1d(lags):
        t = sp.ljungbox(np.asarray(x, float), lags=int(k), model_df=model_df)
        out[f"Q{k}"] = float(t["statistic"].iloc[0])
        out[f"p{k}"] = float(t["p_value"].iloc[0])
    return scalars(**out)


def lagmat(x, lags, prefix="L") -> pd.DataFrame:
    """y and its lags as columns (``y``, ``L1``, ...), rows with missing lags dropped."""
    x = np.asarray(x, float)
    d = pd.DataFrame({"y": x})
    for k in lags:
        d[f"{prefix}{k}"] = d["y"].shift(k)
    return d.dropna().reset_index(drop=True)


def thr_fit(r, xs) -> Fit:
    """An ``sp.threshold`` result (base coefficients and ``above`` shifts)
    as Stata's ``threshold`` reports it: per region the regressors ``xs``
    and the constant (region 2 = base + shift, standard errors from the
    covariance matrix), named ``<x>_r<k>`` and ``cons_r<k>``."""
    p, V = r.params, r.vcov()
    V = pd.DataFrame(np.asarray(V), index=p.index, columns=p.index) if not isinstance(V, pd.DataFrame) else V
    b, se, names = [], [], []
    for k in (1, 2):
        for x in list(xs) + ["Intercept"]:
            keys = [x] if k == 1 else [x, "above" if x == "Intercept" else f"above:{x}"]
            w = pd.Series(1.0, index=keys)
            b.append(float(p[keys].sum()))
            se.append(float(np.sqrt(w @ V.loc[keys, keys] @ w)))
            names.append(("cons" if x == "Intercept" else x) + f"_r{k}")
    return Fit(pd.Series(b, index=names), pd.Series(se, index=names), nobs=int(r.nobs))


def keenan(x, p) -> Fit:
    """Keenan's test as TSA's ``Keenan.test`` computes it: an AR(p) fitted
    by OLS without a constant; its squared fitted values added to that
    regression; the F statistic of the added term rescaled from
    N - p - 1 to N - p - 2 denominator degrees of freedom (N = n - p
    observations), as TSA does, and its p-value from F(1, N - p - 2)."""
    import statspai as sp
    from scipy import stats

    lags = [f"L{k}" for k in range(1, p + 1)]
    d = lagmat(x, range(1, p + 1))
    m = sp.regress("y ~ 0 + " + " + ".join(lags), data=d)
    d["f2"] = np.asarray(m.fitted_values(), float) ** 2
    m2 = sp.regress("y ~ 0 + " + " + ".join(lags) + " + f2", data=d)
    t = sp.test(m2, "f2 = 0")
    df2 = m2.nobs - p - 1
    F = float(t["statistic"]) * (df2 - 1) / df2
    return scalars(F=F, p=stats.f.sf(F, 1, df2 - 1), N=m2.nobs)


def tsay_f(x, p) -> Fit:
    """Tsay's F test (TSA ``Tsay.test``): the cross products x_{t-i} x_{t-j},
    i <= j <= p, added to an OLS AR(p); joint F of the products."""
    import statspai as sp

    lags = [f"L{k}" for k in range(1, p + 1)]
    d = lagmat(x, range(1, p + 1))
    prods = []
    for i in range(1, p + 1):
        for j in range(i, p + 1):
            d[f"c{i}_{j}"] = d[f"L{i}"] * d[f"L{j}"]
            prods.append(f"c{i}_{j}")
    m = sp.regress("y ~ " + " + ".join(lags + prods), data=d)
    t = sp.test(m, [f"{c} = 0" for c in prods])
    return scalars(F=t["statistic"], p=t["pvalue"], N=m.nobs)
