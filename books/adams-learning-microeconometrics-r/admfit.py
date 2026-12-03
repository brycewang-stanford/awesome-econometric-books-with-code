"""Small helpers that put results in the shape of the Stata export.

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``. ``scalars`` wraps several plain numbers as one example
(``pnum`` in the do-files); ``coefs`` wraps a vector of estimates computed
by hand.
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


def q7(x, p) -> float:
    """R's ``quantile(x, p)`` (type 7)."""
    return float(np.quantile(np.asarray(x, float), p))


def bs_index(rng: np.random.Generator, n: int, reps: int) -> np.ndarray:
    """``reps`` bootstrap samples of row numbers 1..n, as the book draws them,
    ``round(runif(n, min = 1, max = n))`` (so the end points are drawn half as
    often as the others). Returned as a (reps, n) array of 1-based indices."""
    return np.rint(rng.uniform(1, n, size=(reps, n))).astype(int)
