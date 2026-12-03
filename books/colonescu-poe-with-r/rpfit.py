"""Put StatsPAI's post-estimation results in the shape of the Stata export.

``tools/compare.py`` compares an example term by term when it has
``params`` and ``std_errors``. The helpers below wrap the results that are
not models, in the order the book-local Stata helpers write them:

* ``lc``: one ``sp.lincom`` / ``sp.nlcom`` result, term ``est`` (``plc``);
* ``nl``: several ``sp.nlcom`` results, terms ``est1, est2, ...`` (``pnl``);
* ``mg``: an ``sp.margins`` / ``sp.margins_at`` table, terms ``m1, m2, ...``
  in row order (``pmg``);
* ``sl``: an ``sp.predictions`` table in row order (``pmg`` after ``margins``).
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


def lc(res) -> Fit:
    return Fit(pd.Series({"est": res["estimate"]}), pd.Series({"est": res["se"]}))


def nl(*results) -> Fit:
    idx = [f"est{j}" for j in range(1, len(results) + 1)]
    return Fit(pd.Series([r["estimate"] for r in results], index=idx),
               pd.Series([r["se"] for r in results], index=idx))


def mg(table: pd.DataFrame) -> Fit:
    col = next(c for c in ("margin", "dy/dx", "dydx", "estimate", "effect") if c in table.columns)
    idx = [f"m{j}" for j in range(1, len(table) + 1)]
    return Fit(pd.Series(table[col].to_numpy(dtype=float), index=idx),
               pd.Series(table["se"].to_numpy(dtype=float), index=idx))


def average_expr(terms) -> str:
    """The mean of ``terms`` as one ``sp.nlcom`` expression.

    The sum is nested as a balanced tree, ``((t1 + t2) + (t3 + t4))``, so
    that its depth grows with log2(n): ``sp.nlcom`` parses a flat sum of a
    thousand terms recursively and exceeds Python's recursion limit.
    """
    terms = [f"({t})" for t in terms]
    n = len(terms)
    while len(terms) > 1:
        terms = [f"({terms[i]} + {terms[i + 1]})" if i + 1 < len(terms) else terms[i]
                 for i in range(0, len(terms), 2)]
    return f"{terms[0]} / {n}"


def summ(data: pd.DataFrame, variables) -> Fit:
    """``sp.sumstats`` with Stata's percentiles, as ``psum`` exports ``summarize, detail``:
    per variable mean (sd), min, p25, p50, p75, max, N."""
    import statspai as sp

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


def scalars(**values) -> Fit:
    """Several numbers as one example: term name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def stata_pctile(x, p: int) -> float:
    """Stata's ``_pctile`` / ``pctile`` rule for an integer percentile ``p``:
    with n p / 100 an integer i, the mean of the i-th and (i+1)-th order
    statistics, otherwise the order statistic above it (integer arithmetic, so
    that 420 x 55 / 100 is exactly 231)."""
    s = np.sort(np.asarray(pd.Series(x).dropna(), float))
    i, rem = divmod(len(s) * int(p), 100)
    return float((s[i - 1] + s[i]) / 2) if rem == 0 else float(s[i])


def sl(table: pd.DataFrame) -> Fit:
    """An ``sp.predictions`` / ``sp.slopes`` table (columns ``estimate``, ``std_error``) in row order."""
    idx = [f"m{j}" for j in range(1, len(table) + 1)]
    return Fit(pd.Series(table["estimate"].to_numpy(dtype=float), index=idx),
               pd.Series(table["std_error"].to_numpy(dtype=float), index=idx))


def r_quantile(x, q: float) -> float:
    """R's default ``quantile(x, q)`` (type 7: linear interpolation between order statistics)."""
    return float(np.quantile(np.asarray(pd.Series(x).dropna(), float), q))


# --- R sandwich's HAC covariances ----------------------------------------------
# sp.lrvar does the kernel sum (with VAR(1) prewhitening and recolouring);
# the bandwidth rules are written out because sandwich gives the estimating
# function of the intercept weight 0 in them, which sp.lrvar's built-in
# "andrews" / "newey-west" rules do not (they weight every column).

def _var1(U):
    Y, Z = U[1:], U[:-1]
    A = np.linalg.solve(Z.T @ Z, Z.T @ Y)
    return Y - Z @ A


def _ar1(x):
    x = x - x.mean()
    y, z = x[1:], x[:-1]
    Z = np.column_stack([np.ones(len(z)), z])
    b = np.linalg.lstsq(Z, y, rcond=None)[0]
    r = y - Z @ b
    return b[1], r @ r / len(y)


def _bw_andrews_qs(U, w):
    a = np.array([_ar1(U[:, j]) for j in range(U.shape[1])])
    rho, s2 = a[:, 0], a[:, 1]
    den = np.sum(w * (np.sqrt(s2) / (1 - rho)) ** 4)
    return 1.3221 * (len(U) * np.sum(w * 4 * rho ** 2 * s2 ** 2 / (1 - rho) ** 8) / den) ** 0.2


def _bw_newey_west(U, w, prewhite):
    m = int(np.floor((3 if prewhite else 4) * (len(U) / 100) ** (2 / 9)))
    if prewhite:
        U = _var1(U)
    n = len(U)
    hw = U @ w
    sig = np.array([np.sum(hw[:n - j] * hw[j:]) / n for j in range(m + 1)])
    s0, s1 = sig[0] + 2 * sig[1:].sum(), 2 * np.sum(np.arange(1, m + 1) * sig[1:])
    return 1.1447 * ((s1 / s0) ** 2) ** (1 / 3) * (n + prewhite) ** (1 / 3)


def sandwich_hac(model, X: pd.DataFrame, kind: str) -> Fit:
    """``vcovHAC`` / ``NeweyWest`` / ``kernHAC`` (R package sandwich, defaults) of an OLS fit.

    ``X`` holds the regressors in the order of ``model.params``, the constant
    as a column of ones named ``Intercept``.
    """
    import statspai as sp

    Xm = X.to_numpy(float)
    e = np.asarray(model.residuals(), float)
    U = Xm * e[:, None]
    n, k = U.shape
    w = np.array([0.0 if c == "Intercept" else 1.0 for c in X.columns])
    if kind == "vcovHAC":
        S, kern, pw, adj = _bw_andrews_qs(U, w), "qs", 0, True
    elif kind == "kernHAC":
        S, kern, pw, adj = _bw_andrews_qs(_var1(U), w), "qs", 1, True
    elif kind == "NeweyWest":
        S, kern, pw, adj = np.floor(_bw_newey_west(U, w, 1)) + 1, "bartlett", 1, False
    else:
        raise ValueError(kind)
    lr = sp.lrvar(U, kernel=kern, bandwidth=S, prewhite=pw, demean=False)
    meat = n * np.asarray(lr.lrvar) * (n / (n - k) if adj else 1.0)
    XtXi = np.linalg.inv(Xm.T @ Xm)
    V = XtXi @ meat @ XtXi
    return Fit(pd.Series(np.asarray(model.params, float), index=model.params.index),
               pd.Series(np.sqrt(np.diag(V)), index=model.params.index), int(n))


CONSTANTS = ("Intercept", "_cons", "const")


def exog_first(res, endog) -> Fit:
    """An ``sp.iv`` fit with its terms in the order exogenous, endogenous, constant.

    The Stata references post ``ivregress`` in this order (``endoglast``).
    StatsPAI 1.47 lists the exogenous regressors first; later releases list
    the endogenous ones first, so the order is fixed here.
    """
    p = res.params
    idx = ([t for t in p.index if t not in endog and t not in CONSTANTS] + list(endog)
           + [t for t in p.index if t in CONSTANTS])
    return Fit(p[idx], res.std_errors[idx], int(res.nobs))
