"""Helpers for the chapters of Croissant, *Microeconometrics with R*.

``tools/compare.py`` compares an example term by term when it has
``params`` and ``std_errors``; ``Fit``, ``scalars`` and ``lc`` put numbers
that are not a model in that shape (the Stata side writes them with
``pnum`` and ``plc``).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import re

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


def vec(values, prefix: str) -> Fit:
    """A vector of numbers as terms ``<prefix>1, <prefix>2, ...``."""
    v = np.asarray(values, dtype=float).ravel()
    return scalars(**{f"{prefix}{j + 1}": x for j, x in enumerate(v)})


def lc(res) -> Fit:
    """One ``sp.lincom`` / ``sp.nlcom`` result, term ``est``."""
    return Fit(pd.Series({"est": float(res["estimate"])}), pd.Series({"est": float(res["se"])}))


def subset(fit, terms, nobs=None) -> Fit:
    """Some of a fit's terms, in the given order."""
    terms = list(terms)
    return Fit(fit.params[terms].astype(float), fit.std_errors[terms].astype(float),
               nobs if nobs is not None else getattr(fit, "nobs", None))


def with_se(fit, se, nobs=None) -> Fit:
    """A fit's coefficients with other standard errors (same order)."""
    p = fit.params.astype(float)
    return Fit(p, pd.Series(np.asarray(se, dtype=float), index=p.index),
               nobs if nobs is not None else getattr(fit, "nobs", None))


def resid(fit) -> np.ndarray:
    r = fit.residuals
    return np.asarray(r() if callable(r) else r, dtype=float)


def fitted(fit) -> np.ndarray:
    f = fit.fitted_values
    return np.asarray(f() if callable(f) else f, dtype=float)


def vc(fit) -> np.ndarray:
    v = fit.vcov
    v = v() if callable(v) else v
    return np.asarray(v, dtype=float)


def dummies(df: pd.DataFrame, col: str, prefix: Optional[str] = None, drop=()) -> list:
    """Add 0/1 columns for the levels of categorical ``col`` that occur in
    ``df``, except the first one (R's treatment contrasts, and Stata's
    ``i.`` base); return their names in level order."""
    s = df[col]
    levels = [lv for lv in s.cat.categories if (s == lv).any()] if hasattr(s, "cat") else sorted(s.unique())
    names = []
    for lv in levels[1:]:
        name = re.sub(r"\W", "_", f"{prefix or col}_{lv}")
        if name in drop:
            continue
        df[name] = (s == lv).astype(float)
        names.append(name)
    return names
