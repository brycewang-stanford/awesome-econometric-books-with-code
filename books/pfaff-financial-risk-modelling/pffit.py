"""Book-wide helpers for the Pfaff port: data preparation as in the book's
listings, and StatsPAI results in the shape of the Stata export.

``tools/compare.py`` compares an example term by term when it has
``params`` and ``std_errors``:

* ``scalars``: several plain numbers as one example (no standard errors);
* ``arch_fit``: an ``sp.garch`` result in the order the book-local
  ``stata/parch.ado`` exports Stata's ``arch`` (mean ``_cons``, ``ARCH_arch1``,
  ``ARCH_garch1``, ``ARCH_cons``, then ``lndfm2_cons`` = ln(nu - 2) for the t
  distribution).

Data preparation (the R functions the listings use):

* ``returnseries``: FRAPO's ``returnseries(x, method="discrete", trim=TRUE)``,
  ``100 * (p / p[-1] - 1)`` with the first row dropped;
* ``locf``: timeSeries' ``interpNA(method="before")``, the last observed
  value carried forward;
* ``eustock_monthly``: ``aggregate(as.zoo(EuStockMarkets), as.yearmon, tail, 1)``;
* ``wednesdays``: the weekly Wednesday series of Chapter 13 (C13R10, C13R14).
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
        t = pd.DataFrame({"value": self.params, "se": self.std_errors})
        return t.to_string() + (f"\nN = {self.nobs}" if self.nobs is not None else "")

    def __repr__(self) -> str:
        return self.summary()


def scalars(**values) -> Fit:
    """Several numbers as one example: term name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def vector(prefix: str, values) -> Fit:
    """A vector of numbers as one example, terms ``<prefix>1``, ``<prefix>2``, ..."""
    v = np.asarray(values, float)
    return scalars(**{f"{prefix}{j}": x for j, x in enumerate(v, 1)})


def arch_fit(r) -> Fit:
    """An ``sp.garch`` GARCH(p, q) result in ``parch``'s order and names."""
    p, s = r.params, r.std_errors
    out = []
    if "mu" in p.index:
        out.append(("_cons", p["mu"], s["mu"]))
    out += [(f"ARCH_arch{k[6:-1]}", p[k], s[k]) for k in p.index if k.startswith("alpha[")]
    out += [(f"ARCH_garch{k[5:-1]}", p[k], s[k]) for k in p.index if k.startswith("beta[")]
    out.append(("ARCH_cons", p["omega"], s["omega"]))
    if "nu" in p.index:
        nu, snu = float(p["nu"]), float(s["nu"])
        out.append(("lndfm2_cons", np.log(nu - 2), snu / (nu - 2)))
    names = [o[0] for o in out]
    return Fit(pd.Series([float(o[1]) for o in out], index=names),
               pd.Series([float(o[2]) for o in out], index=names), nobs=int(r.n))


def returnseries(prices, percentage: bool = True, trim: bool = True):
    """FRAPO ``returnseries(method="discrete")``: (p_t / p_{t-1} - 1), times
    100 with ``percentage``; the first (missing) row dropped with ``trim``."""
    r = prices / prices.shift(1) - 1
    if percentage:
        r = r * 100
    return r.iloc[1:] if trim else r


def locf(frame: pd.DataFrame) -> pd.DataFrame:
    """timeSeries ``interpNA(method="before")``: carry the last observed value forward."""
    return frame.ffill()


def eustock_monthly(eu: pd.DataFrame) -> pd.DataFrame:
    """Month ends of ``EuStockMarkets`` (an R ``ts`` with time in years):
    the last observation of each month, as ``aggregate(..., as.yearmon,
    tail, 1)``. Index: months counted from year 0 (12 * year + month - 1)."""
    month = np.floor(12 * eu.index.to_numpy() + 1e-4).astype(int)
    m = eu.groupby(month).tail(1).copy()
    m.index = pd.Index(month[eu.index.get_indexer(m.index)], name="month")
    return m


def wednesdays(daily: pd.DataFrame, dates: pd.DatetimeIndex) -> pd.DataFrame:
    """Chapter 13's weekly series: every Wednesday from the first to the last
    Wednesday among ``dates`` (``timeSequence(by="week")``), each filled with
    the last daily value on or before it (``interpNA(method="before")`` on
    the union of the two date sets)."""
    wed = dates[dates.dayofweek == 2]
    allwed = pd.date_range(wed[0], wed[-1], freq="7D")
    union = daily.reindex(daily.index.union(allwed))
    return locf(union).loc[allwed]
