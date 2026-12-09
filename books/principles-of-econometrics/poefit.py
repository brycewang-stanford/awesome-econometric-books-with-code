"""Put StatsPAI's post-estimation results in the shape of the Stata export.

``tools/compare.py`` compares an example term by term when it has
``params`` and ``std_errors``. The helpers below wrap the results that are
not models, in the order the book-local Stata helpers write them:

* ``lc``: one ``sp.lincom`` / ``sp.nlcom`` result, term ``est`` (``plc``);
* ``nl``: several ``sp.nlcom`` results, terms ``est1, est2, ...`` (``pnl``);
* ``mg``: an ``sp.margins`` / ``sp.margins_at`` table, terms ``m1, m2, ...``
  in row order (``pmg``);
* ``sl``: an ``sp.slopes`` / ``sp.avg_slopes`` table, in row order (``pmg``).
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
    col = next(c for c in ("margin", "dy/dx", "dydx", "ey/ex", "estimate", "effect") if c in table.columns)
    idx = [f"m{j}" for j in range(1, len(table) + 1)]
    return Fit(pd.Series(table[col].to_numpy(dtype=float), index=idx),
               pd.Series(table["se"].to_numpy(dtype=float), index=idx))


def sl(table: pd.DataFrame) -> Fit:
    idx = [f"m{j}" for j in range(1, len(table) + 1)]
    return Fit(pd.Series(table["estimate"].to_numpy(dtype=float), index=idx),
               pd.Series(table["std_error"].to_numpy(dtype=float), index=idx))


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
