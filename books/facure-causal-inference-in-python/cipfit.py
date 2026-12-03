"""Put StatsPAI results that are not regression models in the shape of the Stata export.

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``. The helpers below wrap other results in that shape:

* ``scalars``: several numbers as one example (Stata ``pnum``);
* ``effect``: the estimate and standard error of a ``CausalResult``
  (``sp.ipw``, ``sp.aipw``, ``sp.match``, ...), term ``ATE``;
* ``coef``: chosen coefficients of a model with their standard errors;
* ``gain``: an ``sp.cate_gain_curve`` result (Stata ``gaincurve``).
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


def effect(res, name: str = "ATE", se: bool = True, nobs: Optional[int] = None) -> Fit:
    """One causal effect with its standard error (or 0 when ``se`` is False)."""
    return Fit(pd.Series({name: float(res.estimate)}),
               pd.Series({name: float(res.se) if se else 0.0}), nobs)


def coef(model, terms: dict, nobs: bool = True) -> Fit:
    """The coefficients ``terms`` (StatsPAI name -> exported name) of a model,
    with standard errors (Stata ``pcoef``)."""
    b = pd.Series({new: float(model.params[old]) for old, new in terms.items()})
    s = pd.Series({new: float(model.std_errors[old]) for old, new in terms.items()})
    return Fit(b, s, int(model.nobs) if nobs else None)


def gain(res) -> tuple[Fit, Fit]:
    """The cumulative effects of an ``sp.cate_gain_curve`` result, term ``k<rows>``,
    and its effects by quantile of the score, term ``q<quantile>`` (Stata
    ``gaincurve``, which writes ``<id>`` and ``<id>_q``)."""
    curve = res.curve
    k = [f"k{int(n)}" for n in curve["n"]]
    q = res.by_quantile.dropna(subset=["effect"])  # NaN: treatment constant in the band
    qn = [f"q{int(i)}" for i in q["quantile"]]
    return (Fit(pd.Series(curve["cumulative_effect"].to_numpy(), index=k), pd.Series(0.0, index=k)),
            Fit(pd.Series(q["effect"].to_numpy(), index=qn), pd.Series(0.0, index=qn)))
