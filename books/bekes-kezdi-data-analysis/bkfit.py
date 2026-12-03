"""Put StatsPAI's descriptive and post-estimation results in the shape of the
Stata export.

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``. The helpers below wrap the numbers that are not a fitted
model, in the order the book-local Stata helpers write them:

* ``scalars``: several named numbers (``pnum``);
* ``stat`` / ``bystats``: ``summarize, detail`` statistics of one variable,
  overall or by group (``pstat``);
* ``lc``: one ``sp.lincom`` / ``sp.nlcom`` result (``plc``);
* ``mg``: an ``sp.margins`` table (``margins, dydx() post`` then ``pex``);
* ``fvdesign``: the columns of a Stata factor-variable varlist.

Only the order of the terms matters to the comparison; the names are for the
reader.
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
    return Fit(pd.Series({"est": res["estimate"]}), pd.Series({"est": res["se"]}))


def mg(table: pd.DataFrame) -> Fit:
    """An ``sp.margins`` table as one example, one term per row."""
    col = next(c for c in ("dy/dx", "margin", "dydx", "estimate") if c in table.columns)
    idx = [str(v) for v in table["variable"]] if "variable" in table.columns else [f"m{j}" for j in range(1, len(table) + 1)]
    return Fit(pd.Series(table[col].to_numpy(dtype=float), index=idx),
               pd.Series(table["se"].to_numpy(dtype=float), index=idx))


def stata_pctile(x, p: float) -> float:
    """Stata's ``summarize, detail`` / ``_pctile`` rule for percentile ``p``:
    with n p / 100 an integer i, the mean of the i-th and (i+1)-th order
    statistics, otherwise the order statistic above it."""
    s = np.sort(np.asarray(pd.Series(x).dropna(), float))
    if len(s) == 0:
        return float("nan")
    i, rem = divmod(len(s) * int(round(p * 100)), 10000)
    if rem == 0:
        return float(s[i - 1] if i >= len(s) else (s[max(i - 1, 0)] + s[i]) / 2)
    return float(s[i])


def describe(x) -> dict:
    """The statistics of Stata's ``summarize, detail`` (``r()`` names)."""
    v = np.asarray(pd.Series(x).dropna(), float)
    n = len(v)
    out = {"N": n, "sum": v.sum(), "mean": v.mean() if n else np.nan,
           "sd": v.std(ddof=1) if n > 1 else np.nan,
           "min": v.min() if n else np.nan, "max": v.max() if n else np.nan}
    for p in (1, 5, 10, 25, 50, 75, 90, 95, 99):
        out[f"p{p}"] = stata_pctile(v, p)
    if n > 1:
        d = v - v.mean()
        m2, m3, m4 = (d ** 2).mean(), (d ** 3).mean(), (d ** 4).mean()
        out["skewness"] = m3 / m2 ** 1.5 if m2 > 0 else np.nan
        out["kurtosis"] = m4 / m2 ** 2 if m2 > 0 else np.nan
    return out


def stat(x, stats, prefix: str = "") -> dict:
    d = describe(x)
    return {f"{prefix}{s}": d[s] for s in stats}


def stats(x, *names) -> Fit:
    """``pstat id var, s(names)``: statistics of one variable."""
    return scalars(**stat(x, names))


def bystats(data: pd.DataFrame, var: str, by: str, *names) -> Fit:
    """``pstat id var, s(names) by(by)``: statistics of ``var`` within each
    level of ``by`` (levels in ascending order, missing levels left out)."""
    out = {}
    for level, g in data[data[by].notna()].groupby(by, sort=True):
        out.update(stat(g[var], names, prefix=f"{level}_"))
    return scalars(**out)


def counts(series) -> Fit:
    """``ptab id var``: the frequency of each level of one variable."""
    vc = pd.Series(series).dropna().value_counts().sort_index()
    return scalars(**{f"n_{k}": v for k, v in vc.items()})


def pctile_nq(x, k: int, g: int) -> float:
    """``pctile, nq(g)``: the k-th of the g - 1 cut points (Stata's rule,
    with n k / g computed exactly)."""
    s = np.sort(np.asarray(pd.Series(x).dropna(), float))
    i, rem = divmod(len(s) * k, g)
    return float((s[i - 1] + s[i]) / 2) if rem == 0 else float(s[i])


def cut_group(x, g: int) -> pd.Series:
    """``egen v = cut(x), group(g)``: codes 0, ..., g - 1 from the
    ``pctile, nq(g)`` cut points (a code counts the cut points <= x)."""
    x = pd.Series(x, dtype=float)
    cuts = np.array([pctile_nq(x, k, g) for k in range(1, g)])
    out = pd.Series(np.searchsorted(cuts, x.to_numpy(), side="right"), index=x.index, dtype=float)
    return out.where(x.notna())


def xtile(x, g: int) -> pd.Series:
    """``xtile v = x, nquantiles(g)``: 1 + the number of ``pctile, nq(g)``
    cut points strictly below x."""
    x = pd.Series(x, dtype=float)
    cuts = np.array([pctile_nq(x, k, g) for k in range(1, g)])
    out = pd.Series(np.searchsorted(cuts, x.to_numpy(), side="left") + 1, index=x.index, dtype=float)
    return out.where(x.notna())


def cut_at(x, at) -> pd.Series:
    """``egen v = cut(x), at(a1, ..., ak)``: the left end of the interval
    [a_i, a_{i+1}) that holds x; missing below a1 or at and above ak."""
    x = pd.Series(x, dtype=float)
    at = np.asarray(at, float)
    i = np.searchsorted(at, x.to_numpy(), side="right") - 1
    ok = (i >= 0) & (i < len(at) - 1) & x.notna().to_numpy()
    return pd.Series(np.where(ok, at[np.clip(i, 0, len(at) - 1)], np.nan), index=x.index)


def stata_order(result, formula_rhs: str) -> Fit:
    """A fit's coefficients in the order of the right-hand side as written.

    The formula parser puts terms made only of categorical factors
    (``C(x)``) before the numeric ones, whatever their place in the formula;
    Stata keeps the varlist order. ``tools/compare.py`` matches terms by
    position, so the coefficients are put back in the written order, with
    the levels of each ``C(x)`` block in their own order."""
    params = pd.Series(result.params, dtype=float)
    ses = pd.Series(result.std_errors, dtype=float).reindex(params.index)
    names = []
    for term in (t.strip() for t in formula_rhs.split("+")):
        if term.startswith("C("):
            bare = term[2:-1]                            # sp.panel names levels var[level]
            names += [p for p in params.index if p.startswith(term + "[") or p.startswith(bare + "[")]
        else:
            names.append(term)
    names += [p for p in params.index if p in ("Intercept", "const")]
    missing = set(params.index) - set(names)
    if missing:
        raise ValueError(f"terms not placed: {sorted(missing)[:5]}")
    return Fit(params[names], ses[names], int(result.nobs))


def fvdesign(df: pd.DataFrame, terms, levels: Optional[pd.DataFrame] = None) -> pd.DataFrame:
    """The regressors of a Stata factor-variable varlist, for ``sp.regress``.

    ``i.x`` is a dummy for each level of x but the lowest; ``a##b`` adds the
    main effects of a and b (unless already in) and their products, a
    dummy for each level but the lowest of a factor; ``a#b`` only the
    products. Terms without ``i.`` are numeric, except inside ``##``,
    where a variable without a prefix is a factor (as in Stata) unless it
    has a ``c.`` prefix. The levels come from ``levels`` (by default
    ``df``), so that a training subset and the full data get the same
    columns; Stata drops the all-zero and collinear ones, and so does
    ``sp.regress``."""
    levels = df if levels is None else levels

    def part(t, factor_default):
        if t.startswith("c."):
            return {t[2:]: df[t[2:]].astype(float)}
        if t.startswith("i.") or factor_default:
            v = t.removeprefix("i.")
            return {f"{v}_{int(k)}": (df[v] == k).astype(float) for k in sorted(levels[v].dropna().unique())[1:]}
        return {t: df[t].astype(float)}

    cols = {}
    for t in terms:
        if "##" in t:
            a, b = (part(x, True) for x in t.split("##"))
            cols.update({k: v for k, v in {**a, **b}.items() if k not in cols})
            cols.update({f"{ka}_X_{kb}": va * vb for ka, va in a.items() for kb, vb in b.items()})
        elif "#" in t:
            a, b = (part(x, False) for x in t.split("#"))
            cols.update({f"{ka}_X_{kb}": va * vb for ka, va in a.items() for kb, vb in b.items()})
        else:
            cols.update({k: v for k, v in part(t, False).items() if k not in cols})
    return pd.DataFrame(cols, index=df.index)


def tslag(df: pd.DataFrame, var: str, k: int, id: str, t: str) -> pd.Series:
    """Stata's ``L<k>.var`` (``F`` for negative k) under ``xtset id t``: the
    value of var in the same unit k periods earlier, missing when that
    period is not in the data. ``t`` must be an integer period."""
    src = df[[id, t, var]].copy()
    src[t] = src[t] + k
    key = pd.MultiIndex.from_frame(df[[id, t]])
    return pd.Series(src.set_index([id, t])[var].reindex(key).to_numpy(), index=df.index)
