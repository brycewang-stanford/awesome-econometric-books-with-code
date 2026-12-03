"""Put StatsPAI results that are not regression models in the shape of the Stata export.

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``. The helpers below wrap other results in that shape:

* ``scalars``: several numbers as one example (Stata ``pnum``);
* ``effect``: the estimate and standard error of a ``CausalResult``
  (``sp.match``, ``sp.ipw``, ``sp.aipw``, ``sp.sdid``, ...), term ``ATE``.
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


def scalars(**values) -> Fit:
    """Several numbers as one example: term name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def slope(model, term: str) -> Fit:
    """One coefficient of a fitted model with its standard error and N, term ``est``
    (Stata ``lincom term`` exported by ``plc``), for regressions whose other
    terms are zero by construction."""
    return Fit(pd.Series({"est": float(model.params[term])}),
               pd.Series({"est": float(model.std_errors[term])}), int(model.nobs))


def effect(res, name: str = "ATE", se: bool = True, nobs: Optional[int] = None) -> Fit:
    """One causal effect with its standard error (or 0 when ``se`` is False)."""
    return Fit(pd.Series({name: float(res.estimate)}),
               pd.Series({name: float(res.se) if se else 0.0}), nobs)


def gain(res) -> tuple[Fit, Fit]:
    """The cumulative effects of an ``sp.cate_gain_curve`` result, term ``k<rows>``,
    and its effects by quantile of the score, term ``q<quantile>`` (Stata
    ``gaincurve``, which writes ``<id>`` and ``<id>_q``)."""
    curve = res.curve
    k = [f"k{int(n)}" for n in curve["n"]]
    q = res.by_quantile
    qn = [f"q{int(i)}" for i in q["quantile"]]
    return (Fit(pd.Series(curve["cumulative_effect"].to_numpy(), index=k), pd.Series(0.0, index=k)),
            Fit(pd.Series(q["effect"].to_numpy(), index=qn), pd.Series(0.0, index=qn)))


def cumulative_curve(dataset: pd.DataFrame, prediction: str, y: str, t: str,
                     min_periods: int = 30, steps: int = 100) -> Fit:
    """The book's cumulative sensitivity (elasticity) curve: the slope and
    standard error of ``sp.regress(y ~ t)`` among the top ``rows`` units by
    ``prediction``, for ``rows`` = min_periods, min_periods + size // steps,
    ..., size; term ``k<rows>`` (Stata ``cumcurve``). Ties keep the data
    order (stable sort)."""
    import statspai as sp

    size = dataset.shape[0]
    ordered = dataset.sort_values(prediction, ascending=False, kind="mergesort").reset_index(drop=True)
    n_rows = list(range(min_periods, size, size // steps)) + [size]
    fits = {r: sp.regress(f"Q('{y}') ~ Q('{t}')", data=ordered.head(r)) for r in n_rows}
    b = {f"k{r}": m.params.iloc[1] for r, m in fits.items()}
    s = {f"k{r}": m.std_errors.iloc[1] for r, m in fits.items()}
    return Fit(pd.Series(b), pd.Series(s))
