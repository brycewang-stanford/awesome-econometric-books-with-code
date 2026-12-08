"""Helpers for the chapters of Train, *Discrete Choice Methods with Simulation*.

- ``Fit``, ``scalars``, ``lc``: put numbers that are not a model (shares, a
  log likelihood, an ``sp.nlcom`` result) in the shape ``tools/compare.py``
  compares term by term. The Stata side writes them with ``pnum`` and
  ``plc``.
- ``to_long``: the wide mlogit data sets in long form, one row per choice
  situation and alternative, alternatives in alphabetical order as R's
  ``dfidx`` sorts them.
- ``logit_probs``: conditional-logit probabilities from a linear index.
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


def lc(res) -> Fit:
    """One ``sp.nlcom`` / ``sp.lincom`` result: the estimate and its standard error."""
    return Fit(pd.Series({"est": float(res["estimate"])}), pd.Series({"est": float(res["se"])}))


def to_long(wide: pd.DataFrame, stubs, case: str, choice: str, sep: str = ".") -> pd.DataFrame:
    """Wide mlogit data (columns ``<stub><sep><alt>``) in long form.

    Adds ``alt`` (string), ``chosen`` (1/0) and keeps the case-level
    columns; rows are sorted by case and alternative (alphabetical)."""
    d = wide.copy()
    d[choice] = d[choice].astype(str)
    long = pd.wide_to_long(d, list(stubs), i=case, j="alt", sep=sep, suffix=r"\w+").reset_index()
    long["alt"] = long["alt"].astype(str)
    long["chosen"] = (long[choice] == long["alt"]).astype(float)
    return long.sort_values([case, "alt"]).reset_index(drop=True)


def logit_probs(xb, groups) -> np.ndarray:
    """exp(xb) / sum of exp(xb) within each group."""
    xb = np.asarray(xb, dtype=float)
    g = pd.Series(xb).groupby(np.asarray(groups))
    e = np.exp(xb - g.transform("max").to_numpy())
    return e / pd.Series(e).groupby(np.asarray(groups)).transform("sum").to_numpy()


def shares(p, alt) -> Fit:
    """Mean probability of each alternative, terms named after the alternatives."""
    m = pd.Series(np.asarray(p, dtype=float)).groupby(np.asarray(alt)).mean()
    return scalars(**{str(k): v for k, v in m.items()})
