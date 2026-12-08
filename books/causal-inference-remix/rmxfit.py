"""Put results that are not models in the shape of the Stata export.

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``. ``nums`` wraps several named numbers, in the order the
book-local Stata helper ``stata/pnum.ado`` writes them; ``est`` wraps one
estimate with its standard error (``pest``).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import pandas as pd


@dataclass
class Fit:
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None


def nums(**values) -> Fit:
    """Several named numbers as one example (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def est(b, se, n: Optional[int] = None, name: str = "est") -> Fit:
    """One estimate and its standard error (term ``est``)."""
    return Fit(pd.Series({name: float(b)}), pd.Series({name: float(se)}), n)
