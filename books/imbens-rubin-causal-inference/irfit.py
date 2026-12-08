"""Helpers shared by the chapter scripts of the Imbens-Rubin port.

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``. These helpers put results that are not regression fits in
that shape:

* ``scalars(name=value, ...)``: several numbers as one example (Stata ``pnum``);
* ``est(result)``: the estimate and standard error of a ``CausalResult`` as
  term ``est`` (Stata ``pest``);
* ``lalonde(...)``: the NSW treated units with a comparison group, earnings in
  thousands of dollars and the two zero-earnings indicators, as in the book.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd

from ir_data import read


@dataclass
class Fit:
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None


def scalars(**values) -> Fit:
    """Several numbers as one example: term name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def est(result, nobs: Optional[int] = None) -> Fit:
    """Point estimate and standard error of a StatsPAI causal result, term ``est``."""
    return Fit(pd.Series({"est": float(result.estimate)}),
               pd.Series({"est": float(result.se)}), nobs)


EARN = ["re74", "re75", "re78"]


def nsw_experiment() -> pd.DataFrame:
    """Dehejia-Wahba's NSW experimental sample (445), earnings in $1,000."""
    d = read("dehejia_nsw_dw").drop(columns="data_id").astype(float)
    return _prep(d)


def lalonde(comparison: str = "cps") -> pd.DataFrame:
    """The 185 NSW treated units with the CPS or PSID comparison group."""
    nsw = read("dehejia_nsw_dw").drop(columns="data_id").astype(float)
    ctrl = read(f"dehejia_{comparison}_controls").drop(columns="data_id").astype(float)
    d = pd.concat([nsw[nsw["treat"] == 1], ctrl], ignore_index=True)
    return _prep(d)


def _prep(d: pd.DataFrame) -> pd.DataFrame:
    d = d.copy()
    for c in EARN:
        d[c] = d[c] / 1000
    d["u74"] = (d["re74"] == 0).astype(float)
    d["u75"] = (d["re75"] == 0).astype(float)
    return d


COVS = ["age", "education", "black", "hispanic", "married", "nodegree",
        "re74", "re75", "u74", "u75"]
