"""Put results in the shape of the Stata export (see ``tools/compare.py``).

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``. The helpers below wrap results that are not models, in
the order the book-local Stata helpers write them (``pnum``, ``pvec``,
``pcoef`` in ``stata/``).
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


def vec(values, prefix: str = "v") -> Fit:
    """A vector (or a matrix, row by row) as terms ``prefix1, prefix2, ...`` (``pvec``)."""
    a = np.asarray(values, dtype=float).ravel()
    idx = [f"{prefix}{j}" for j in range(1, len(a) + 1)]
    return Fit(pd.Series(a, index=idx), pd.Series(0.0, index=idx))


def coefs(model, terms, nobs: Optional[int] = None) -> Fit:
    """Selected coefficients and standard errors of a model (``pcoef``)."""
    b = pd.Series(model.params, dtype=float)[list(terms)]
    se = pd.Series(model.std_errors, dtype=float)[list(terms)]
    n = nobs if nobs is not None else int(getattr(model, "nobs", None) or model.data_info["nobs"])
    return Fit(b, se, n)


def bse(b, se, names, nobs: Optional[int] = None) -> Fit:
    """Estimates and standard errors given as arrays."""
    return Fit(pd.Series(np.asarray(b, float), index=names), pd.Series(np.asarray(se, float), index=names), nobs)


def stata_pctile(x, p: float) -> float:
    """Stata's ``_pctile`` / ``summarize, detail`` rule for percentile ``p``:
    with n p / 100 an integer i, the mean of the i-th and (i+1)-th order
    statistics, otherwise the order statistic above it."""
    s = np.sort(np.asarray(pd.Series(x).dropna(), float))
    n = len(s)
    q = n * p / 100
    i = int(np.floor(q + 1e-9))
    if abs(q - round(q)) < 1e-9 and 0 < round(q) < n:
        i = int(round(q))
        return float((s[i - 1] + s[i]) / 2)
    return float(s[min(int(np.ceil(q - 1e-9)), n) - 1])


def f32(x):
    """Round to Stata's ``float`` storage type (``gen``/``predict`` without ``double``)."""
    return np.asarray(x, dtype=np.float32).astype(np.float64)


def _pair(v) -> tuple:
    if isinstance(v, (tuple, list, np.ndarray)):
        return float(v[0]), float(v[1])
    return float(v), float(v)


def rd(res) -> Fit:
    """An ``sp.rdrobust`` result in the order ``stata/prd.ado`` exports
    ``rdrobust``: tau_cl (conventional s.e.), tau_bc (robust s.e.), h_l, h_r,
    b_l, b_r, N_h_l, N_h_r; N."""
    mi = res.model_info
    h_l, h_r = _pair(mi["bandwidth_h"])
    b_l, b_r = _pair(mi["bandwidth_b"])
    cl, rb = mi["conventional"], mi["robust"]
    names = ["tau_cl", "tau_bc", "h_l", "h_r", "b_l", "b_r", "N_h_l", "N_h_r"]
    b = [cl["estimate"], rb["estimate"], h_l, h_r, b_l, b_r, mi["n_effective_left"], mi["n_effective_right"]]
    se = [cl["se"], rb["se"]] + [0.0] * 6
    return bse(b, se, names, int(mi["n_left"] + mi["n_right"]))


def dens(res) -> Fit:
    """An ``sp.rddensity`` result in the order ``stata/prdens.ado`` exports
    ``rddensity``: density left and right (s.e.), T, p-value, h_l, h_r,
    N_h_l, N_h_r."""
    mi = res.model_info
    names = ["f_l", "f_r", "T_q", "pv_q", "h_l", "h_r", "N_h_l", "N_h_r"]
    b = [mi["density_left"], mi["density_right"], res.estimate, res.pvalue, mi["bandwidth_left"],
         mi["bandwidth_right"], mi["n_eff_left"], mi["n_eff_right"]]
    se = [mi["se_left"], mi["se_right"]] + [0.0] * 6
    return bse(b, se, names)
