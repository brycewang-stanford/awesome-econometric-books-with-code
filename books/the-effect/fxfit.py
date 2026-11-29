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


def _fit(rows, nobs=None) -> Fit:
    names = [r[0] for r in rows]
    return Fit(pd.Series([float(r[1]) for r in rows], index=names),
               pd.Series([float(r[2]) if len(r) > 2 else 0.0 for r in rows], index=names), nobs)


def _pair(v) -> tuple:
    if isinstance(v, (tuple, list)) or hasattr(v, "__len__"):
        return float(v[0]), float(v[1])
    return float(v), float(v)


def rd(res) -> Fit:
    """An ``sp.rdrobust`` result, as ``prd`` exports ``rdrobust``."""
    mi = res.model_info
    h_l, h_r = _pair(mi["bandwidth_h"])
    b_l, b_r = _pair(mi["bandwidth_b"])
    cl, rb = mi["conventional"], mi["robust"]
    return _fit(
        [
            ("tau_cl", cl["estimate"], cl["se"]),
            ("tau_bc", rb["estimate"], rb["se"]),
            ("h_l", h_l), ("h_r", h_r), ("b_l", b_l), ("b_r", b_r),
            ("N_h_l", mi["n_effective_left"]), ("N_h_r", mi["n_effective_right"]),
        ],
        nobs=int(mi["n_left"] + mi["n_right"]),
    )


def dens(res) -> Fit:
    """An ``sp.rddensity`` result, as ``prdens`` exports ``rddensity``."""
    mi = res.model_info
    return _fit(
        [
            ("f_l", mi["density_left"], mi["se_left"]),
            ("f_r", mi["density_right"], mi["se_right"]),
            ("T_q", res.estimate), ("pv_q", res.pvalue),
            ("h_l", mi["bandwidth_left"]), ("h_r", mi["bandwidth_right"]),
            ("N_h_l", mi["n_eff_left"]), ("N_h_r", mi["n_eff_right"]),
        ]
    )


