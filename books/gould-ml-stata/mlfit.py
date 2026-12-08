"""Put StatsPAI's results in the shape of the Stata export (ML book).

``tools/compare.py`` compares an example term by term (by name, or by
position with the constant ``_cons`` apart) when it has ``params`` and
``std_errors``. The book's ``ml`` models carry ancillary parameters in
their own equations (``/lnsigma``, ``/lngamma``, ``/lns_u``); the
do-files export those as separate scalars, so the helpers below keep only
the regression coefficients in an example, or put several named numbers
in one:

* ``fit``: a StatsPAI result with some terms dropped or renamed;
* ``scalars``: several plain numbers as one example (no standard errors);
* ``table``: named estimates with standard errors (``pall``'s ``eq_name``
  terms for multi-equation models).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Mapping, Optional

import pandas as pd


@dataclass
class Fit:
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None

    def summary(self) -> str:
        t = pd.DataFrame({"coef": self.params, "se": self.std_errors})
        return t.to_string() + (f"\nN = {self.nobs}" if self.nobs is not None else "")

    def __repr__(self) -> str:
        return self.summary()


def fit(res, drop: Iterable[str] = (), rename: Optional[Mapping[str, str]] = None) -> Fit:
    """A StatsPAI result without the terms in ``drop`` (and renamed)."""
    b = pd.Series(res.params, dtype=float).drop(list(drop))
    se = pd.Series(res.std_errors, dtype=float).reindex(b.index)
    if rename:
        b, se = b.rename(index=rename), se.rename(index=rename)
    return Fit(b, se, int(res.nobs))


def scalars(**values) -> Fit:
    """Several numbers as one example: term name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def table(b: Mapping[str, float], se: Mapping[str, float], nobs: Optional[int] = None) -> Fit:
    """Named estimates and standard errors as one example."""
    b = pd.Series(b, dtype=float)
    return Fit(b, pd.Series(se, dtype=float).reindex(b.index), nobs)
