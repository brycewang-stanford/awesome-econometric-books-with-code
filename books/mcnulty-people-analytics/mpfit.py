"""Shared pieces of the McNulty chapters (*Handbook of Regression Modeling in People Analytics*).

* ``Fit`` / ``scalars``: several numbers as one example for ``tools/compare.py``
  (no standard errors), and ``table`` for estimates with standard errors;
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


def salespeople() -> pd.DataFrame:
    return read("salespeople").dropna().reset_index(drop=True)
