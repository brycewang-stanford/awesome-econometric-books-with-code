"""Put results that are not models in the shape of the Stata export.

``tools/compare.py`` compares an example term by term when it has
``params`` and ``std_errors``:

* ``scalars(name=value, ...)``: several numbers as one example (Stata ``pnum``);
* ``lc(sp.lincom(...))``: one linear combination, term ``est`` (Stata ``plc``);
* ``table(df, cols)``: a table of numbers, one term per row and column.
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
    return Fit(pd.Series({"est": res["estimate"]}), pd.Series({"est": res["se"]}))


def vector(prefix: str, values) -> Fit:
    """A vector of numbers as terms ``prefix1, prefix2, ...``."""
    v = np.asarray(values, dtype=float).ravel()
    return scalars(**{f"{prefix}{j + 1}": x for j, x in enumerate(v)})


def ols_slr(y, x):
    """OLS intercept and slope of y on x, one replication per row.

    ``y`` is (r, n); ``x`` is (r, n) or (n,) when it is fixed over the
    replications. The closed form of a simple regression: the same numbers
    as ``sp.regress("y ~ x")`` on each replication, without the overhead of
    10,000 calls.
    """
    y = np.asarray(y, float)
    x = np.broadcast_to(np.asarray(x, float), y.shape)
    xd = x - x.mean(axis=1, keepdims=True)
    b1 = (xd * y).sum(axis=1) / (xd ** 2).sum(axis=1)
    b0 = y.mean(axis=1) - b1 * x.mean(axis=1)
    return b0, b1


def endog_first(model, *endog) -> Fit:
    """An IV fit with the instrumented regressors first, as Stata's
    ``ivregress`` reports them (StatsPAI lists them after the exogenous
    regressors). Only the order changes."""
    names = list(model.params.index)
    terms = list(endog) + [n for n in names if n not in endog]
    return Fit(model.params[terms], model.std_errors[terms], int(model.nobs))
