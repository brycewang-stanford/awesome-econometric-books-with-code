"""Shared pieces of the McNulty chapters (*Handbook of Regression Modeling in People Analytics*).

* ``Fit`` / ``scalars``: several numbers as one example for ``tools/compare.py``
  (no standard errors), and ``table`` for estimates with standard errors;
* ``pseudo_r2``: the pseudo-R² measures of ``DescTools::PseudoR2`` from the
  log likelihoods of a fitted model and of its null model (StatsPAI reports
  McFadden's only);
* ``salespeople()``: complete cases, as the book's chapters use them.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd

from hrpa_data import read


@dataclass
class Fit:
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None

    def summary(self) -> str:
        t = pd.DataFrame({"value": self.params, "se": self.std_errors})
        return t.to_string() + (f"\nN = {self.nobs}" if self.nobs is not None else "")

    def __repr__(self) -> str:
        return self.summary()


def scalars(**values) -> Fit:
    """Several numbers as one example: name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def table(values: dict, ses: Optional[dict] = None, nobs: Optional[int] = None) -> Fit:
    """Named estimates with standard errors as one example."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    se = pd.Series({k: float((ses or {}).get(k, 0.0)) for k in s.index})
    return Fit(s, se, nobs)


def pseudo_r2(ll: float, ll0: float, n: int, y=None, p=None) -> dict:
    """McFadden, Cox-Snell, Nagelkerke (and Tjur, given outcome y and fitted p)."""
    out = {
        "mcfadden": 1 - ll / ll0,
        "coxsnell": 1 - np.exp(2 * (ll0 - ll) / n),
    }
    out["nagelkerke"] = out["coxsnell"] / (1 - np.exp(2 * ll0 / n))
    if y is not None:
        y, p = np.asarray(y), np.asarray(p)
        out["tjur"] = p[y == 1].mean() - p[y == 0].mean()
    return out


def salespeople() -> pd.DataFrame:
    return read("salespeople").dropna().reset_index(drop=True)
