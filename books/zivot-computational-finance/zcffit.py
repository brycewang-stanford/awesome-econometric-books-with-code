"""Helpers shared by the chapter scripts (Zivot book).

* ``monthly``: R's ``to.monthly(x, OHLC=FALSE)`` -- the last trading day of
  each month -- for one or more of the daily price series, merged as
  ``merge()`` merges them, optionally restricted to a ``"1998-01::2012-05"``
  sample;
* ``daily``: the merged daily prices, optionally restricted to a sample;
* ``simple``: ``na.omit(Return.calculate(p, method="simple"))``;
* ``Fit`` / ``scalars``: several numbers as one example, in the shape that
  ``tools/compare.py`` compares term by term with ``pnum`` in ``stata/``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd

from zcf_data import read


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
    """Several numbers as one example: term name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def vector(prefix: str, values) -> dict:
    """``{prefix1: v1, prefix2: v2, ...}`` (or keyed by the Series' index)."""
    if isinstance(values, pd.Series):
        return {f"{prefix}{k}": float(v) for k, v in values.items()}
    return {f"{prefix}{j + 1}": float(v) for j, v in enumerate(np.ravel(values))}


def _sample(df: pd.DataFrame, smpl: Optional[str]) -> pd.DataFrame:
    if smpl is None:
        return df
    lo, hi = smpl.split("::")
    return df.loc[lo:hi] if isinstance(df.index, pd.DatetimeIndex) else df.loc[pd.Period(lo, "M"):pd.Period(hi, "M")]


def daily(*names: str, smpl: Optional[str] = None) -> pd.DataFrame:
    """Merged daily prices (``"msft"`` -> ``msftDailyPrices``), columns MSFT, ..."""
    frames = [read(f"{n}DailyPrices") for n in names]
    return _sample(pd.concat(frames, axis=1, join="outer"), smpl)


def monthly(*names: str, smpl: Optional[str] = None) -> pd.DataFrame:
    """``to.monthly(merge(...), OHLC=FALSE)``: the last trading day of each
    month, indexed by month (``yearmon``), then the ``smpl`` months."""
    d = daily(*names)
    m = d.groupby(d.index.to_period("M")).tail(1)
    m.index = m.index.to_period("M")
    m.index.name = "month"
    return _sample(m, smpl)


def simple(prices: pd.DataFrame) -> pd.DataFrame:
    """``na.omit(Return.calculate(prices, method="simple"))``."""
    return (prices / prices.shift(1) - 1).dropna()
