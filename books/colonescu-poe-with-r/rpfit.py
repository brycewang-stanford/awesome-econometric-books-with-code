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


CONSTANTS = ("Intercept", "_cons", "const")


def exog_first(res, endog) -> Fit:
    """An ``sp.iv`` fit with its terms in the order exogenous, endogenous, constant.

    The Stata references post ``ivregress`` in this order (``endoglast``).
    StatsPAI 1.48.0 lists the constant first, then the endogenous and the
    exogenous regressors, so the order is fixed here.
    """
    p = res.params
    idx = ([t for t in p.index if t not in endog and t not in CONSTANTS] + list(endog)
           + [t for t in p.index if t in CONSTANTS])
    return Fit(p[idx], res.std_errors[idx], int(res.nobs))
