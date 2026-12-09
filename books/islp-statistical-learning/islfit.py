"""Shapes for the ISLP chapter scripts.

``tools/compare.py`` compares an example term by term when it has
``params`` and ``std_errors``; ``scalars`` and ``vector`` put plain numbers
in that shape (the Stata side writes them with ``pnum``).

Up to StatsPAI 1.47.0 this module also held NumPy versions of R's orthogonal
``poly()`` and of LDA / QDA with the book's covariance divisors. StatsPAI
1.48.0 has them (the formula term ``poly()`` and ``sp.discrim``), so the
scripts use those.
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


def vector(prefix: str, values) -> Fit:
    """A vector of numbers as terms ``prefix1, prefix2, ...``."""
    v = np.asarray(values, dtype=float).ravel()
    return scalars(**{f"{prefix}{j + 1}": x for j, x in enumerate(v)})
