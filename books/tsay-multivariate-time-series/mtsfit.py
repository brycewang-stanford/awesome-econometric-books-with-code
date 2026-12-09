"""Put StatsPAI's results in the shape of the Stata export (Tsay, *Multivariate
Time Series Analysis with R and Financial Applications*).

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``. The helpers below wrap the results that are not single
models, in the order the book-local Stata helpers (``stata/*.ado``) write them.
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


def mts_order(soc: pd.DataFrame, k: int, n: int) -> pd.DataFrame:
    """The criteria of MTS ``VARorder`` from the log likelihoods of ``sp.varsoc``.

    ``VARorder`` fits every order on the common sample of ``n - maxlag``
    observations, as ``varsoc`` does, but reports
    ``ln|Sigma_p| + c(n) p k^2 / n`` with the full length ``n`` in the penalty
    and without the constants of the log likelihood:
    ``ln|Sigma_p| = -2 LL / Tc - k (1 + ln 2 pi)``."""
    tc = n - int(soc.index.max())
    lnd = -2 * soc["LL"] / tc - k * (1 + np.log(2 * np.pi))
    npar = soc.index.to_numpy() * k * k
    return pd.DataFrame({"AIC": lnd + 2 * npar / n, "BIC": lnd + np.log(n) * npar / n,
                         "HQ": lnd + 2 * np.log(np.log(n)) * npar / n})


def mts_order_fit(soc: pd.DataFrame, k: int, n: int) -> Fit:
    m = mts_order(soc, k, n)
    return scalars(**{f"{c}_{lag}": m.loc[lag, c] for lag in m.index for c in m.columns})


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


def mts_ecm_data(x: pd.DataFrame, p: int, w: pd.DataFrame, const: bool) -> pd.DataFrame:
    """The regression data of MTS ``ECMvar1(x, p, wt, include.const)``.

    MTS pads the first difference with a zero (``dx[1] = 0``), starts the
    sample at ``t = p`` (so the first row uses that zero as its longest lagged
    difference), and, without a constant, demeans ``w``. Columns: ``D_<x>``,
    ``L_<w>``, ``L<l>D_<x>`` for l = 1..p-1."""
    dx = x.diff().fillna(0.0)
    wa = w if const else w - w.mean()
    out = pd.concat([dx.add_prefix("D_"), wa.shift(1).add_prefix("L_")]
                    + [dx.shift(l).add_prefix(f"L{l}D_") for l in range(1, p)], axis=1)
    return out.iloc[p - 1:].reset_index(drop=True)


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


def arch_fit(r) -> Fit:
    """An ``sp.garch`` GARCH(1,1) fit in the order of ``stata/parch.ado``:
    the mean (``_cons``, if any), ``ARCH_arch1``, ``ARCH_garch1``,
    ``ARCH_cons`` (the variance intercept; ``_cons`` when there is no mean,
    as ``parch`` names the first equation's constant)."""
    p, s = r.params, r.std_errors
    keys = (["mu"] if "mu" in p.index else []) + ["alpha[1]", "beta[1]", "omega"]
    names = (["_cons", "ARCH_arch1", "ARCH_garch1", "ARCH_cons"] if "mu" in p.index
             else ["ARCH_arch1", "ARCH_garch1", "_cons"])
    return Fit(pd.Series(p[keys].to_numpy(float), index=names),
               pd.Series(s[keys].to_numpy(float), index=names), nobs=int(r.n))


def march_q(a, lags: int = 10) -> Fit:
    """The first statistic of MTS ``MarchTest`` from ``sp.march_test``: the
    Ljung-Box Q(m) of e_t = a_t' C0^{-1} a_t - k, where a_t is centred and C0
    is the sample covariance (divisor n - 1). Terms Q<m>, p<m> (Stata
    ``wntestq``)."""
    import statspai as sp

    t = sp.march_test(np.asarray(a, dtype=float), lags=lags)
    return scalars(**{f"Q{lags}": t.loc["Q(m)", "statistic"], f"p{lags}": t.loc["Q(m)", "p"]})


def march_rest(a, lags: int = 10) -> Fit:
    """The other three statistics of MTS ``MarchTest`` from ``sp.march_test``:
    the rank-based test, Q_k(m) of the squared series and its robust version
    (terms rank, rank_p, Qk, Qk_p, robust, robust_p; ``stata/pmq.ado``)."""
    import statspai as sp

    t = sp.march_test(np.asarray(a, dtype=float), lags=lags)
    out = {}
    for row, name in (("rank", "rank"), ("Q_k(m)", "Qk"), ("robust", "robust")):
        out[name] = t.loc[row, "statistic"]
        out[f"{name}_p"] = t.loc[row, "p"]
    return scalars(**out)
