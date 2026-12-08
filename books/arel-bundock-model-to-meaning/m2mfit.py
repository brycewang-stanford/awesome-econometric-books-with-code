"""Put results that are not models in the shape of the Stata export.

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``. The marginaleffects-style functions of StatsPAI
(``sp.predictions``, ``sp.comparisons``, ``sp.slopes``, ``sp.hypotheses``
and their ``avg_`` forms) return tables; ``tab`` turns the ``estimate`` and
``std_error`` columns of such a table into one example whose terms are its
rows, in order (``r1``, ``r2``, ...). The Stata side posts the same numbers
with ``margins ..., post`` (``pex``) or writes them one by one with the
book-local helper ``stata/prow.ado``; the terms are matched by position.
``nums`` wraps named numbers without standard errors (``stata/pnum.ado``),
``est`` one estimate with its standard error (``stata/pest.ado``).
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


def tab(table: pd.DataFrame, rows=None) -> Fit:
    """The estimates and standard errors of a marginaleffects-style table.

    ``rows`` keeps only these rows (positions), in this order."""
    t = table if rows is None else table.iloc[list(rows)]
    names = [f"r{i + 1}" for i in range(len(t))]
    return Fit(pd.Series(t["estimate"].to_numpy(dtype=float), index=names),
               pd.Series(t["std_error"].to_numpy(dtype=float), index=names))


def nums(**values) -> Fit:
    """Several named numbers as one example (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def est(b, se, n: Optional[int] = None, name: str = "est") -> Fit:
    """One estimate and its standard error (term ``est``)."""
    return Fit(pd.Series({name: float(b)}), pd.Series({name: float(se)}), n)
