"""Put results that are not models in the shape of the Stata export.

``tools/compare.py`` compares an example term by term when it has
``params`` and ``std_errors``:

* ``scalars(name=value, ...)``: several numbers as one example (Stata ``pnum``);
* ``vector(prefix, values)``: numbers as terms ``prefix1, prefix2, ...``;
* ``coefs(result, names)``: coefficients and standard errors of a result
  under the names the do-file exports.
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


def vector(prefix: str, values) -> Fit:
    """A vector of numbers as terms ``prefix1, prefix2, ...``."""
    v = np.asarray(values, dtype=float).ravel()
    return scalars(**{f"{prefix}{j + 1}": x for j, x in enumerate(v)})


def coefs(params, ses, names=None, nobs=None) -> Fit:
    """Coefficients and standard errors as one example."""
    b = pd.Series(np.asarray(params, float), index=names if names is not None else params.index)
    s = pd.Series(np.asarray(ses, float), index=b.index)
    return Fit(b, s, nobs)


def arima_fit(r, exog=()) -> Fit:
    """An ``sp.arima`` result in the order of Stata's e(b): regressors, AR, MA,
    sigma, then the mean (``compare.py`` matches the constant by name)."""
    p, s = r.params, r.std_errors
    arma = [k for k in p.index if k.startswith("ar.L")] + [k for k in p.index if k.startswith("ma.L")]
    sig = float(np.sqrt(p["sigma2"]))
    names = list(exog) + arma + ["sig"] + (["const"] if "const" in p.index else [])
    b = [p[k] for k in exog] + [p[k] for k in arma] + [sig] + ([p["const"]] if "const" in p.index else [])
    se = ([s[k] for k in exog] + [s[k] for k in arma] + [s["sigma2"] / (2 * sig)]
          + ([s["const"]] if "const" in p.index else []))
    return Fit(pd.Series(b, index=names), pd.Series(se, index=names), nobs=int(r.n))


def reorder(fit, names) -> Fit:
    """A fitted model's coefficients in the order of Stata's e(b) (``names``;
    the constant is matched by name)."""
    p, s = pd.Series(fit.params), pd.Series(fit.std_errors)
    idx = list(names) + [k for k in p.index if k not in names]
    n = getattr(fit, "nobs", None) or getattr(fit, "n_obs", None)
    return Fit(p[idx], s[idx], int(n) if n is not None else None)
