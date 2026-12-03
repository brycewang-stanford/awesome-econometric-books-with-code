"""Put StatsPAI's results in the shape of the Stata export (Becketti book).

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


def pick(fit, names, rename=None) -> Fit:
    """Terms ``names`` of a fit, in that order (the order of the Stata command),
    renamed by ``rename`` (StatsPAI name -> Stata name)."""
    rename = rename or {}
    idx = [rename.get(n, n) for n in names]
    return Fit(pd.Series(fit.params[names].to_numpy(float), index=idx),
               pd.Series(fit.std_errors[names].to_numpy(float), index=idx),
               getattr(fit, "nobs", None))


def nlfit(fit) -> Fit:
    """An ``sp.nls`` fit named as Stata's ``nl`` stores it (``b0:_cons`` -> ``b0__cons``)."""
    names = list(fit.params.index)
    return pick(fit, names, {n: f"{n}__cons" for n in names})
