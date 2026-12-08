"""Put StatsPAI's results in the shape of the Stata export.

``tools/compare.py`` compares an example term by term when it has
``params`` and ``std_errors``. The helpers below build such objects in the
order the book-local Stata helpers in ``stata/`` write them:

* ``gfit``: a GLM fit with the deviance, the Pearson chi2 and the log
  likelihood appended (``pglm``); the terms in Stata's order;
* ``order``: a model's coefficients in Stata's order (``pex``);
* ``allp``: every coefficient of a multi-equation model in Stata's order,
  terms ``m1, m2, ...`` (``pall``);
* ``scalars``: several named numbers (``pnum``).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Sequence

import numpy as np
import pandas as pd

CONST = ("Intercept", "const", "_cons", "(Intercept)")


@dataclass
class Fit:
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None


def _nobs(model):
    n = getattr(model, "nobs", None)
    if n is None:
        n = getattr(model, "n_obs", None)
    return None if n is None else int(n)


def order(model, first: Sequence[str] = (), drop: Sequence[str] = (), nobs=None) -> Fit:
    """``model``'s coefficients with the terms ``first`` first (Stata's
    varlist order: the formula parser puts ``C()`` terms first), then the
    others in their order; ``drop`` leaves terms out."""
    b = pd.Series(model.params, dtype=float)
    se = pd.Series(model.std_errors, dtype=float).reindex(b.index)
    missing = [t for t in first if t not in b.index]
    if missing:
        raise KeyError(f"{missing} not in {list(b.index)}")
    idx = list(first) + [t for t in b.index if t not in first and t not in drop]
    return Fit(b[idx], se[idx], _nobs(model) if nobs is None else nobs)


def gfit(model, first: Sequence[str] = (), ll: bool = True, nobs=None, negate: bool = False) -> Fit:
    """A GLM fit as ``pglm`` writes it: coefficients (Stata's order), then
    deviance, Pearson chi2 and (unless ``ll=False``) the log likelihood.
    ``negate`` reverses the signs of the coefficients: the log-log model of
    y is the complementary log-log model of 1 - y with opposite signs."""
    f = order(model, first, nobs=nobs)
    if negate:
        f = Fit(-f.params, f.std_errors, f.nobs)
    d = model.diagnostics
    extra = {"deviance": d["Deviance"], "pearson": d["Pearson chi2"]}
    if ll:
        extra["ll"] = d["Log-Likelihood"]
    b = pd.concat([f.params, pd.Series(extra, dtype=float)])
    se = pd.concat([f.std_errors, pd.Series(0.0, index=list(extra))])
    return Fit(b, se, f.nobs)


def terms(b, se=None, nobs=None) -> Fit:
    """Numbers in Stata's order as terms ``m1, m2, ...`` (``pall``)."""
    b = np.asarray(b, float)
    se = np.zeros_like(b) if se is None else np.asarray(se, float)
    idx = [f"m{j}" for j in range(1, len(b) + 1)]
    return Fit(pd.Series(b, index=idx), pd.Series(se, index=idx), nobs)


def allp(model, names: Sequence[str], nobs=None) -> Fit:
    """The coefficients ``names`` of a multi-equation model, in Stata's
    order, as terms ``m1, m2, ...`` (``pall``)."""
    b = pd.Series(model.params, dtype=float)
    se = pd.Series(model.std_errors, dtype=float).reindex(b.index)
    missing = [t for t in names if t not in b.index]
    if missing:
        raise KeyError(f"{missing} not in {list(b.index)}")
    return terms(b[list(names)], se[list(names)], _nobs(model) if nobs is None else nobs)


def scalars(**values) -> Fit:
    """Several numbers as one example: term name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def f32(x):
    """A variable created by ``generate`` without ``double``: Stata stores it as float."""
    return pd.Series(x).astype(np.float32).astype(float)


def mg(table: pd.DataFrame, variables: Sequence[str] = ()) -> Fit:
    """An ``sp.margins`` table as ``pmg`` writes ``margins, dydx()``: the rows
    ``variables`` in Stata's order (default: as they are), terms ``m1, ...``."""
    t = table.set_index("variable") if "variable" in table.columns else table
    if variables:
        t = t.loc[list(variables)]
    col = next(c for c in ("dy/dx", "dydx", "margin", "contrast") if c in t.columns)
    return terms(t[col], t["se"])
