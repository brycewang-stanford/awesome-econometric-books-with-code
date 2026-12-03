"""Shape non-model results like the Stata export, for ``tools/compare.py``.

``tools/compare.py`` compares an example term by term when it has
``params`` and ``std_errors`` (terms matched by position, the constant set
aside). The do-files write the same terms with ``pnum`` (named numbers) and
``pmat`` (the elements of a matrix, in order).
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


def vec(values, prefix: str = "v") -> Fit:
    """A vector as one example, terms ``v1, v2, ...`` (``pmat``)."""
    v = np.asarray(values, float).ravel()
    idx = [f"{prefix}{j}" for j in range(1, len(v) + 1)]
    return Fit(pd.Series(v, index=idx), pd.Series(0.0, index=idx))


def est(b, se, name: str = "est", nobs: Optional[int] = None) -> Fit:
    """One estimate with its standard error."""
    return Fit(pd.Series({name: float(b)}), pd.Series({name: float(se)}), nobs)


def pick(res, terms, nobs: bool = True) -> Fit:
    """The coefficients ``terms`` of a fitted model, in that order."""
    return Fit(res.params[terms].astype(float), res.std_errors[terms].astype(float),
               int(res.nobs) if nobs and getattr(res, "nobs", None) is not None else None)
