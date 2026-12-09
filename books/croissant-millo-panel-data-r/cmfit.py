"""Helpers for the Croissant–Millo chapters.

``tools/compare.py`` compares an example term by term when it has
``params`` and ``std_errors``; ``Fit`` and ``scalars`` put numbers that are
not a model in that shape (the Stata side writes them with ``pnum``).
``unit_ols`` runs one ``sp.regress`` per unit (``pvcm(model="within")``),
for the residual sums of squares of ``pooltest``.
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


# --- unit-by-unit OLS ---------------------------------------------------------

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
