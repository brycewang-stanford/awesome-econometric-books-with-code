"""Put StatsPAI's post-estimation results in the shape of the Stata export.

``tools/compare.py`` compares an example term by term when it has
``params`` and ``std_errors``. The helpers below wrap the results that are
not models, in the order the book-local Stata helpers write them:

* ``lc``: one ``sp.lincom`` / ``sp.nlcom`` result, term ``est`` (``plc``);
* ``nl``: several ``sp.nlcom`` results, terms ``est1, est2, ...`` (``pnl``);
* ``mg``: an ``sp.margins`` / ``sp.margins_at`` table, terms ``m1, m2, ...``
  in row order (``pmg``).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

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


# The covariate set of the book's NHEFS models, in Stata's order
#   sex race c.age##c.age ib(last).education c.smokeintensity##c.smokeintensity
#   c.smokeyrs##c.smokeyrs ib(last).exercise ib(last).active c.wt71##c.wt71
EDUC = "C(education, Treatment(5))"
EXER = "C(exercise, Treatment(2))"
ACT = "C(active, Treatment(2))"
COVARS = (f"sex + race + age + I(age**2) + {EDUC} + smokeintensity + I(smokeintensity**2) + smokeyrs"
          f" + I(smokeyrs**2) + {EXER} + {ACT} + wt71 + I(wt71**2)")
COVAR_NAMES = (["sex", "race", "age", "I(age ** 2)"] + [f"{EDUC}[T.{k}.0]" for k in (1, 2, 3, 4)]
               + ["smokeintensity", "I(smokeintensity ** 2)", "smokeyrs", "I(smokeyrs ** 2)"]
               + [f"{EXER}[T.{k}.0]" for k in (0, 1)] + [f"{ACT}[T.{k}.0]" for k in (0, 1)]
               + ["wt71", "I(wt71 ** 2)"])


def pick(res, names) -> Fit:
    """Coefficients of a StatsPAI fit in the order of Stata's ``e(b)``
    (constant last)."""
    index = list(res.params.index)
    const = next((c for c in ("Intercept", "_cons", "const") if c in index), None)
    src = list(names) + ([const] if const else [])
    labels = list(names) + (["_cons"] if const else [])
    nobs = getattr(res, "nobs", None) or getattr(res, "n_obs", None)
    return Fit(pd.Series(res.params[src].to_numpy(), index=labels),
               pd.Series(res.std_errors[src].to_numpy(), index=labels),
               nobs=int(nobs) if nobs is not None else None)
