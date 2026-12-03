"""Put results in the shape of the Stata export for ``tools/compare.py``.

Most numbers of this book are means, variances, probabilities, densities
and method-of-moments estimates, not regression coefficients. The helpers
wrap them as one example with named terms, in the order the book-local
Stata helper ``stata/pnum.ado`` writes them:

* ``scalars(name=value, ...)``: several named numbers, no standard errors;
* ``series(values, prefix)``: a vector, terms ``<prefix>1, <prefix>2, ...``;
* ``est(names, b, se)``: estimates with standard errors;

Kernel densities are computed by ``sp.kdensity`` in the chapter scripts.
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
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def series(values, prefix: str) -> Fit:
    v = np.asarray(values, dtype=float).ravel()
    idx = [f"{prefix}{j}" for j in range(1, len(v) + 1)]
    return Fit(pd.Series(v, index=idx), pd.Series(0.0, index=idx))


def est(names, b, se) -> Fit:
    return Fit(pd.Series(np.asarray(b, dtype=float), index=list(names)),
               pd.Series(np.asarray(se, dtype=float), index=list(names)))
