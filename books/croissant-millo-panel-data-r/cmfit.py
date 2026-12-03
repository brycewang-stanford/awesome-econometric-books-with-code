"""Helpers for the Croissant–Millo chapters.

``tools/compare.py`` compares an example term by term when it has
``params`` and ``std_errors``; ``Fit`` and ``scalars`` put numbers that are
not a model in that shape (the Stata side writes them with ``pnum``).

The other helpers compute, from StatsPAI fits, what ``plm`` has and
StatsPAI does not (each one is listed in the book's StatsPAI problem file):

* ``re_variant``: one-way random effects with the Amemiya or Nerlove
  variance components (``random.method``), by quasi-demeaning
  and ``sp.regress``;
* ``cd_stats``: Pesaran's CD statistic and the average (absolute)
  correlation of ``pcdtest`` from a residual series;
* ``unit_ols``: the unit-by-unit OLS fits of ``pvcm(model="within")`` and
  the mean-group estimator of ``pmg``;
* ``swamy``: Swamy's random-coefficients estimator (``pvcm(model="random")``);
* ``cce``: Pesaran's common correlated effects estimators, mean group and
  pooled (``pcce``; ``pmg(model="cmg")`` has the same slopes);
* ``cips``: Pesaran's CIPS panel unit root statistic (``cipstest``).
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


def scalars(**values) -> Fit:
    """Several numbers as one example: term name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def lc(res) -> Fit:
    """One ``sp.lincom`` / ``sp.nlcom`` result, term ``est``."""
    return Fit(pd.Series({"est": float(res["estimate"])}), pd.Series({"est": float(res["se"])}))


def subset(fit, terms, nobs=None) -> Fit:
    """Some of a fit's terms, in the given order."""
    terms = list(terms)
    return Fit(fit.params[terms].astype(float), fit.std_errors[terms].astype(float),
               nobs if nobs is not None else getattr(fit, "nobs", None))


# --- one-way random effects with plm's other variance components -------------

def re_variant(data: pd.DataFrame, y: str, xs: list[str], entity: str, time: str, method: str):
    """``plm(model="random", random.method=method)`` for a balanced panel.

    The variance components (plm's defaults for each method):

    * ``amemiya``: from the within residuals with the overall intercept,
      sigma2_e = SSR_w / (NT - N), sigma2_u = (T mean_i(ebar_i^2) - sigma2_e) / T;
    * ``nerlove``: sigma2_e = SSR_w / NT, sigma2_u = the variance (divisor
      N - 1) of the estimated fixed effects.

    Returns ``(fit, components)``: the OLS fit of the quasi-demeaned data
    (``sp.regress``; plm's standard errors are the classical ones of that
    regression) and a ``Fit`` with ``sigma2_e``, ``sigma2_u``, ``theta``.
    """
    import statspai as sp

    d = data[[y, *xs, entity, time]].dropna().copy()
    g = d[entity]
    T = d.groupby(entity).size()
    if T.nunique() != 1:
        raise ValueError("re_variant: balanced panels only")
    T, N, n = int(T.iloc[0]), d[entity].nunique(), len(d)
    mean = lambda v: d.groupby(entity)[v].transform("mean")
    fe = sp.panel(d, f"{y} ~ {' + '.join(xs)}", entity=entity, time=time, method="fe")
    b = fe.params[xs].to_numpy(float)
    X, Xm = d[xs].to_numpy(float), np.column_stack([mean(v) for v in xs])
    ew = d[y].to_numpy(float) - mean(y).to_numpy() - (X - Xm) @ b
    ssr = float(ew @ ew)
    if method == "amemiya":
        c = d[y].mean() - X.mean(0) @ b
        e = d[y].to_numpy(float) - c - X @ b
        ebar = pd.Series(e).groupby(g.to_numpy()).mean()
        s2e = ssr / (n - N)
        s2u = (T * float(np.mean(ebar ** 2)) - s2e) / T
    elif method == "nerlove":
        a = (d.groupby(entity)[y].mean() - d.groupby(entity)[xs].mean() @ b)
        s2e = ssr / n
        s2u = float(a.var(ddof=1))
    else:
        raise ValueError(method)
    theta = 1 - np.sqrt(s2e / (s2e + T * s2u))
    t = pd.DataFrame({"_y": d[y] - theta * mean(y), "_c": 1 - theta})
    for v in xs:
        t[v] = d[v] - theta * mean(v)
    fit = sp.regress(f"_y ~ _c + {' + '.join(xs)} - 1", data=t)
    return fit, scalars(sigma2_e=s2e, sigma2_u=s2u, theta=theta)


# --- cross-sectional dependence ----------------------------------------------

def cd_stats(resid: pd.Series, entity, time, w: Optional[np.ndarray] = None) -> Fit:
    """``pcdtest``'s statistics from a residual (or any) series.

    For every pair of units the correlation over their common periods
    (``cor(use = "pairwise.complete.obs")``) and the number T_ij of those
    periods; ``cd`` is Pesaran's sqrt(2 / (N (N - 1))) sum sqrt(T_ij) rho_ij,
    ``mean_rho`` and ``mean_absrho`` the averages of rho_ij and |rho_ij|. With a
    spatial weights matrix ``w`` (units in sorted order) only the pairs with
    a nonzero weight count (the local CD test).
    """
    wide = pd.DataFrame({"e": np.asarray(resid, float), "i": np.asarray(entity),
                         "t": np.asarray(time)}).pivot(index="t", columns="i", values="e")
    E = wide.to_numpy(float)
    N = E.shape[1]
    rows = []
    for i in range(N):
        for j in range(i + 1, N):
            if w is not None and w[i, j] == 0 and w[j, i] == 0:
                continue
            m = ~np.isnan(E[:, i]) & ~np.isnan(E[:, j])
            if m.sum() < 3:
                continue
            a, b = E[m, i] - E[m, i].mean(), E[m, j] - E[m, j].mean()
            rows.append((np.sqrt(m.sum()) * (a @ b) / np.sqrt((a @ a) * (b @ b)),
                         (a @ b) / np.sqrt((a @ a) * (b @ b))))
    r = np.array(rows)
    npairs = len(r)
    cd = np.sqrt(1 / npairs) * r[:, 0].sum()
    return scalars(cd=cd, mean_rho=r[:, 1].mean(), mean_absrho=np.abs(r[:, 1]).mean())


# --- unit-by-unit OLS and mean group -----------------------------------------

def unit_ols(data: pd.DataFrame, formula: str, entity: str) -> pd.DataFrame:
    """One ``sp.regress`` per unit: a frame of coefficients (one row per unit)
    with the residual sum of squares and degrees of freedom."""
    import statspai as sp

    rows = {}
    for key, d in data.groupby(entity, sort=True):
        f = sp.regress(formula, data=d)
        r = f.params.astype(float).copy()
        r["_ssr"] = float(np.sum(np.asarray(f.residuals(), float) ** 2))
        r["_df"] = float(f.df_resid)
        rows[key] = r
    return pd.DataFrame(rows).T


def mean_group(coefs: pd.DataFrame, nobs: Optional[int] = None) -> Fit:
    """Pesaran and Smith's mean group: the average of the unit coefficients,
    standard errors sd / sqrt(N) (``pmg``, Stata ``xtmg``)."""
    c = coefs.drop(columns=[k for k in ("_ssr", "_df") if k in coefs.columns])
    n = len(c)
    return Fit(c.mean(), c.std(ddof=1) / np.sqrt(n), nobs)


def swamy(data: pd.DataFrame, formula: str, entity: str,
          first_term: bool = False) -> tuple[Fit, np.ndarray]:
    """Swamy's random-coefficients GLS from one ``sp.regress`` per unit.

    Delta = the covariance of the unit coefficients (divisor N - 1) minus the
    average of their OLS covariance matrices (the first term alone if the
    difference is not positive semi-definite, or with ``first_term``: Stata's
    ``xtrc`` always uses the first term alone); beta = sum_i W_i b_i with
    W_i proportional to (V_i + Delta)^-1, Var(beta) = (sum_i (V_i + Delta)^-1)^-1.
    A coefficient a unit cannot estimate (a collinear term) is replaced by
    the average of the others in Delta and gets no weight in that unit, as
    in ``plm``. Returns the fit and Delta (``pvcm``'s ``Delta``).
    """
    import statspai as sp

    fits = [sp.regress(formula, data=d) for _, d in data.groupby(entity, sort=True)]
    names = list(max((f.params.index for f in fits), key=len))
    B = np.array([f.params.reindex(names).to_numpy(float) for f in fits])
    keep = ~np.isnan(B)
    B = np.where(keep, B, np.nanmean(B, axis=0))
    V = [f.vcov().reindex(index=names, columns=names).fillna(0.0).to_numpy(float) for f in fits]
    N = len(fits)
    D = B - B.mean(0)
    D1 = D.T @ D / (N - 1)
    delta = D1 - sum(V) / N
    if first_term or np.any(np.linalg.eigvalsh(delta) < 0):
        delta = D1
    W = []
    for v, k in zip(V, keep):
        w = np.zeros_like(v)
        w[np.ix_(k, k)] = np.linalg.inv((v + delta)[np.ix_(k, k)])
        W.append(w)
    cov = np.linalg.inv(sum(W))
    beta = cov @ sum(w @ b for w, b in zip(W, B))
    return Fit(pd.Series(beta, names), pd.Series(np.sqrt(np.diag(cov)), names),
               sum(int(f.nobs) for f in fits)), delta


def cce(data: pd.DataFrame, y: str, xs: list[str], entity: str, time: str,
        model: str = "mg", trend: bool = False, unit_t: bool = False) -> Fit:
    """``pcce``: every unit's y and x are projected off its own coefficients on
    the cross-sectional (period) means of y and x and a constant (and a
    trend); the CCE mean group averages the unit slopes of those residuals
    (standard errors sd / sqrt(N)), the pooled CCE regresses them all at
    once, with Pesaran's nonparametric variance as ``plm`` computes it
    (1/N_obs and 1/min(T_i)^2 scaling). In an unbalanced panel those two
    scalings do not cancel; ``unit_t=True`` scales every unit's X'MX by its
    own T_i instead (as Stata's ``xtdcce2``). Balanced panels: the same.
    The fit's ``resid`` are ``pcce``'s residuals M_i (y_i - X_i b), with the
    unit's own b_i for the mean group.
    """
    d = data[[y, *xs, entity, time]].dropna().sort_values([entity, time]).copy()
    bars = d.groupby(time)[[y, *xs]].transform("mean")
    XMX, XMy, coefs, parts = [], [], [], []
    for _, g in d.groupby(entity, sort=True):
        H = np.column_stack([bars.loc[g.index].to_numpy(float), np.ones(len(g))])
        if trend:
            H = np.column_stack([H, np.arange(1, len(g) + 1)])
        M = np.eye(len(g)) - H @ np.linalg.pinv(H)
        X, yy = g[xs].to_numpy(float), g[y].to_numpy(float)
        XMX.append(X.T @ M @ X)
        XMy.append(X.T @ M @ yy)
        coefs.append(np.linalg.pinv(XMX[-1]) @ XMy[-1])
        parts.append((g.index, M, X, yy))
    C = np.array(coefs)
    n = len(C)
    dem = C - C.mean(0)
    if model == "mg":
        b = C.mean(0)
        cov = dem.T @ dem / (n * (n - 1))
    else:
        sXMX = sum(XMX)
        b = np.linalg.solve(sXMX, sum(XMy))
        Ti = d.groupby(entity, sort=True).size().to_numpy(float)
        if unit_t:
            A_ = [A / t for A, t in zip(XMX, Ti)]
            R = sum(A @ np.outer(e, e) @ A for A, e in zip(A_, dem)) / (n - 1)
            psi = sum(A_) / n
        else:
            R = sum(A @ np.outer(e, e) @ A for A, e in zip(XMX, dem)) / ((n - 1) * Ti.min() ** 2)
            psi = sXMX / len(d)
        pinv = np.linalg.inv(psi)
        cov = pinv @ R @ pinv / n
    fit = Fit(pd.Series(b, xs), pd.Series(np.sqrt(np.diag(cov)), xs), len(d))
    resid = pd.Series(np.nan, index=data.index)
    for (idx, M, X, yy), bi in zip(parts, C):
        resid.loc[idx] = M @ (yy - X @ (bi if model == "mg" else b))
    fit.resid = resid
    return fit


def cips(x: pd.Series, entity: pd.Series, time: pd.Series, lags: int = 2, kind: str = "drift") -> Fit:
    """Pesaran's CIPS statistic as ``plm::cipstest`` (``model = "cmg"``, not
    truncated): for every unit the cross-sectionally augmented ADF regression
    of dx on x_{t-1}, dx_{t-1..t-lags}, the period means of all of these and
    a constant (``kind="drift"``) or none (``"none"``); CIPS is the mean
    of the t statistics of x_{t-1}. Periods are consecutive integers."""
    import statspai as sp

    d = pd.DataFrame({"x": np.asarray(x, float), "i": np.asarray(entity), "t": np.asarray(time)})
    d = d.sort_values(["i", "t"])
    g = d.groupby("i").x
    d["de"], d["le"] = g.diff(), g.shift(1)
    cols = ["de", "le"]
    for k in range(1, lags + 1):
        d[f"d{k}e"] = d.groupby("i").de.shift(k)
        cols.append(f"d{k}e")
    d = d.dropna(subset=cols)
    for c in cols:
        d[c + "_bar"] = d.groupby("t")[c].transform("mean")
    rhs = " + ".join(cols[1:] + [c + "_bar" for c in cols])
    f = f"de ~ {rhs}" + (" - 1" if kind == "none" else "")
    tv = [float(sp.regress(f, data=u).tvalues["le"]) for _, u in d.groupby("i", sort=True)]
    return scalars(cips=np.mean(tv))
