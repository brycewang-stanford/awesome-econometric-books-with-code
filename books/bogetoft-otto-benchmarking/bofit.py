"""Put StatsPAI's frontier results in the shape of the Stata export (Bogetoft and Otto).

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``. The helpers below name StatsPAI's estimates as the
book-local Stata helpers in ``stata/`` write them:

* ``frontier_fit``: ``sp.frontier`` as ``pfront`` exports ``frontier``: the
  frontier coefficients and ``_cons``, then ``lnsig2v`` and ``lnsig2u``.
  StatsPAI estimates ln sigma, Stata ln sigma^2: the value and its standard
  error are doubled;
* ``frontier_sigma``: sigma_u, sigma_v, sigma^2, lambda, the log likelihood
  and the LR test of sigma_u = 0, as ``pfront`` exports them as ``<id>_sigma``;
* ``vector``: one number per observation (``te1`` ... ``teN``), as ``pvec``
  exports a variable.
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


def frontier_fit(r) -> Fit:
    """An ``sp.frontier`` result with Stata's names (``lnsig2v``, ``lnsig2u``)."""
    p, s = r.params, r.std_errors
    keys = [k for k in p.index if not k.startswith("ln_sigma")]
    b = [float(p[k]) for k in keys] + [2 * float(p["ln_sigma_v"]), 2 * float(p["ln_sigma_u"])]
    se = [float(s[k]) for k in keys] + [2 * float(s["ln_sigma_v"]), 2 * float(s["ln_sigma_u"])]
    names = keys + ["lnsig2v", "lnsig2u"]
    return Fit(pd.Series(b, index=names), pd.Series(se, index=names), nobs=int(r.nobs))


def frontier_sigma(r) -> Fit:
    """sigma_u, sigma_v, sigma^2 = sigma_u^2 + sigma_v^2, lambda = sigma_u / sigma_v,
    the log likelihood and the LR statistic of sigma_u = 0 (no standard errors)."""
    su = float(np.exp(r.params["ln_sigma_u"]))
    sv = float(np.exp(r.params["ln_sigma_v"]))
    d = r.diagnostics
    v = pd.Series({"sigma_u": su, "sigma_v": sv, "sigma2": su**2 + sv**2, "lambda": su / sv,
                   "ll": float(d["log_likelihood"]), "lr": float(d["lr_no_inefficiency"])})
    return Fit(v, pd.Series(0.0, index=v.index))


def vector(values, prefix: str = "te") -> Fit:
    """One number per observation, named ``<prefix>1`` ... ``<prefix>N``."""
    a = np.asarray(values, dtype=float)
    idx = [f"{prefix}{i}" for i in range(1, len(a) + 1)]
    return Fit(pd.Series(a, index=idx), pd.Series(0.0, index=idx))


def mode_efficiency(r, data: pd.DataFrame, y: str, x: list[str], cost: bool = False) -> np.ndarray:
    """exp(-M[u | e]), the conditional-mode efficiency of Jondrow et al. (1982)
    (Benchmarking ``teMode.sfa``, Stata ``predict, m``), from StatsPAI's estimates
    in plain NumPy: StatsPAI has no such option (only ``"bc"`` and ``"jlms"``).
    Half-normal: M[u | e] = max(0, -s e sigma_u^2 / sigma^2), s = 1 for a
    production frontier, -1 for a cost frontier."""
    b = r.params
    e = data[y].to_numpy(float) - b["_cons"] - data[x].to_numpy(float) @ b[x].to_numpy(float)
    su2 = float(np.exp(2 * b["ln_sigma_u"]))
    sv2 = float(np.exp(2 * b["ln_sigma_v"]))
    sign = -1.0 if cost else 1.0
    mode = np.maximum(0.0, -sign * e * su2 / (su2 + sv2))
    return np.exp(-mode)
