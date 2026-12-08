"""Put StatsPAI's results in the shape of the Stata export (Rosenbaum, iTOS).

``tools/compare.py`` compares an example term by term when it has
``params`` and ``std_errors``. The sensitivity analyses of this book have no
standard errors: each example is a set of named numbers (p-value, deviate,
statistic, expectation, variance, ...), written by the do-files in
``stata/`` with ``pnum`` / ``pvec`` under the same names.

* ``scalars``: several plain numbers as one example;
* ``wr_terms``: the five numbers of a weighted rank test
  (``sp.weighted_rank``, one weighting): ``pval``, ``dev``, ``stat``,
  ``ex``, ``var``; on StatsPAI's scale, sums over blocks (the author's R
  functions report means over the I blocks: statistic and expectation
  divided by I, variance by I squared);
* ``blocks``: long data (block-major, treated first) as an I x J array, as
  the R examples do with ``t(matrix(x, J, I))``.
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
        return pd.DataFrame({"value": self.params}).to_string()

    def __repr__(self) -> str:
        return self.summary()


def scalars(**values) -> Fit:
    """Several numbers as one example: term name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def wr_terms(r, prefix: str = "") -> dict:
    """pval, dev, stat, ex, var of a one-weighting ``sp.weighted_rank`` result."""
    return {prefix + "pval": r.pvalue, prefix + "dev": r.deviate,
            prefix + "stat": r.statistic, prefix + "ex": r.expectation,
            prefix + "var": r.variance}


def wr_fit(r) -> Fit:
    return scalars(**wr_terms(r))


def blocks(x, J: int) -> np.ndarray:
    """Long, block-major data (treated first) as an I x J array."""
    v = np.asarray(x, dtype=float)
    return v.reshape(len(v) // J, J)
