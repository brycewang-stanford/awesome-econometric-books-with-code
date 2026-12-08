"""Helpers shared by the chapter scripts (QuantEcon lectures).

* ``Fit`` / ``scalars``: several numbers as one example, in the shape that
  ``tools/compare.py`` compares term by term with ``pnum`` in ``stata/``;
* ``vector``: ``{prefix1: v1, prefix2: v2, ...}`` for a vector of numbers.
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
        t = pd.DataFrame({"value": self.params, "se": self.std_errors})
        return t.to_string() + (f"\nN = {self.nobs}" if self.nobs is not None else "")

    def __repr__(self) -> str:
        return self.summary()


def scalars(**values) -> Fit:
    """Several numbers as one example: term name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def vector(prefix: str, values) -> dict:
    """``{prefix1: v1, prefix2: v2, ...}`` (or keyed by the Series' index)."""
    if isinstance(values, pd.Series):
        return {f"{prefix}{k}": float(v) for k, v in values.items()}
    return {f"{prefix}{j + 1}": float(v) for j, v in enumerate(np.ravel(values))}


def const(params: pd.Series) -> float:
    """The constant of a fit, whichever name StatsPAI gives it (``Intercept``
    for ``sp.regress``; ``_cons`` for ``sp.poisson`` in StatsPAI 1.47, which
    the main branch renames to ``Intercept``)."""
    for name in ("Intercept", "_cons", "const"):
        if name in params.index:
            return float(params[name])
    raise KeyError("no constant")
