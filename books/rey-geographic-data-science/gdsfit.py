"""Put numbers that are not regression results in the shape of the Stata export.

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``. ``nums(a=1.0, b=2.0)`` wraps named numbers in that shape,
with zero standard errors, in the order the book-local Stata helper ``pnum``
writes them (``pnum <id> a <expr> b <expr>``). ``sub(res, terms)`` keeps the
named terms of a fitted model, for example the regressors of a spatial model
without its spatial parameter, which Stata keeps in another equation.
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


def nums(**values) -> Fit:
    idx = list(values)
    return Fit(pd.Series([float(v) for v in values.values()], index=idx),
               pd.Series(np.zeros(len(idx)), index=idx))


def sub(res, terms, nobs: Optional[int] = None) -> Fit:
    p = pd.Series(res.params, dtype=float)
    s = pd.Series(res.std_errors, dtype=float)
    return Fit(p.reindex(terms), s.reindex(terms), nobs)
