"""Put StatsPAI's results in the shape of the Stata export (Baltagi book).

``tools/compare.py`` compares an example term by term when it has
``params`` and ``std_errors`` (by name when both sides use the same names,
otherwise by position, the constant ``_cons`` apart). The helpers below
build such objects where a StatsPAI result keeps part of what Stata
exports elsewhere (variance components in ``model_info``, test statistics
in dicts):

* ``Fit``: coefficients and standard errors (and N);
* ``scalars``: several plain numbers as one example (no standard errors);
* ``with_aux``: a fitted model plus auxiliary parameters (sigma_u, ...),
  in the order the book-local ``stata/pxall.ado`` writes them.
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
        t = pd.DataFrame({"coef": self.params, "se": self.std_errors})
        return t.to_string() + (f"\nN = {self.nobs}" if self.nobs is not None else "")

    def __repr__(self) -> str:
        return self.summary()


def scalars(**values) -> Fit:
    """Several numbers as one example: term name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def with_aux(model, nobs: Optional[int] = None, **aux) -> Fit:
    """``model``'s coefficients followed by auxiliary parameters.

    ``aux`` maps a name to ``(estimate, standard error)``. The constant is
    renamed ``_cons`` so that it is matched with Stata's constant.
    """
    b = pd.Series(model.params, dtype=float).rename(
        lambda k: "_cons" if k in ("const", "Intercept", "(Intercept)") else k)
    se = pd.Series(model.std_errors, dtype=float).reindex(model.params.index)
    se.index = b.index
    for k, (v, s) in aux.items():
        b[k], se[k] = float(v), float(s)
    if nobs is None:
        nobs = getattr(model, "nobs", None) or getattr(model, "n_obs", None)
    return Fit(b, se, int(nobs) if nobs is not None else None)


def gmm_fit(r) -> Fit:
    """An ``sp.xtabond`` result (its coefficient table ``detail``)."""
    d = r.detail
    return Fit(pd.Series(d["coefficient"].to_numpy(float), index=d["variable"]),
               pd.Series(d["se"].to_numpy(float), index=d["variable"]),
               int(r.model_info["n_obs"]))


def keep(model, terms, nobs: Optional[int] = None) -> Fit:
    """Only ``terms`` of a fitted model (e.g. the slopes of a dummy-variable fit)."""
    b = pd.Series(model.params, dtype=float)[terms]
    se = pd.Series(model.std_errors, dtype=float)[terms]
    if nobs is None:
        nobs = getattr(model, "nobs", None)
    return Fit(b, se, int(nobs) if nobs is not None else None)


def re_binary(r) -> Fit:
    """An ``sp.panel_probit`` / ``sp.panel_logit`` random-effects fit with
    ``lnsig2u`` = ln sigma_u^2 appended, as Stata's ``xtprobit, re`` reports
    it (standard error by the delta method from that of sigma_u)."""
    m = r.model_info
    s, se = m["sigma_u"], m["se_sigma_u"]
    return with_aux(r, lnsig2u=(2 * np.log(s), 2 * se / s))
