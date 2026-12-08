"""Put StatsPAI's results in the shape of the Stata export (Daníelsson book).

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``. The helpers below name and order the results as the
book-local Stata helpers in ``stata/`` write them (copied and adapted from
``books/tsay-financial-data-r/tsfit.py``):

* ``arch_fit``: ``sp.garch`` as ``parch`` exports ``arch`` (Stata's order:
  ``ARCH_arch1``, ``ARCH_garch1``, ``ARCH_cons``; the degrees of freedom of
  the t distribution as ``ln(nu - 2)``);
* ``gjr_fit``: ``sp.garch(model="gjr", mean=False)`` as ``pgjr`` exports
  ``arch, noconstant arch(1) tarch(1) garch(1)``;
* ``scalars``: several plain numbers as one example; ``vec``: a series of
  numbers named ``<prefix>1``, ``<prefix>2``, ...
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


def vec(prefix: str, values) -> Fit:
    """A series of numbers as one example, named prefix1, prefix2, ..."""
    v = np.asarray(values, float).ravel()
    return scalars(**{f"{prefix}{j}": x for j, x in enumerate(v, 1)})


def arch_fit(r) -> Fit:
    """An ``sp.garch`` result without a mean in Stata's order."""
    p, s = r.params, r.std_errors
    out = [(f"ARCH_arch{k[6:-1]}", p[k], s[k]) for k in p.index if k.startswith("alpha[")]
    out += [(f"ARCH_garch{k[5:-1]}", p[k], s[k]) for k in p.index if k.startswith("beta[")]
    out.append(("ARCH_cons", p["omega"], s["omega"]))
    if "nu" in p.index:
        nu, snu = float(p["nu"]), float(s["nu"])
        out.append(("lndfm2_cons", np.log(nu - 2), snu / (nu - 2)))
    names = [o[0] for o in out]
    return Fit(pd.Series([float(o[1]) for o in out], index=names),
               pd.Series([float(o[2]) for o in out], index=names), nobs=int(r.n))


def gjr_fit(r) -> Fit:
    """``sp.garch(model="gjr", mean=False)``: omega, alpha1, gamma1, beta1."""
    p, s = r.params, r.std_errors
    keys = ["omega", "alpha[1]", "gamma[1]", "beta[1]"]
    names = ["omega", "a1", "g1", "b1"]
    return Fit(pd.Series(p[keys].to_numpy(float), index=names),
               pd.Series(s[keys].to_numpy(float), index=names), nobs=int(r.n))


def bs(X, P, r, sigma, T) -> dict:
    """The book's Black-Scholes function (Listing 6.1): call, put, deltas, gamma."""
    from scipy.stats import norm

    P = np.asarray(P, float)
    d1 = (np.log(P / X) + (r + 0.5 * sigma ** 2) * T) / (sigma * np.sqrt(T))
    d2 = d1 - sigma * np.sqrt(T)
    call = P * norm.cdf(d1) - X * np.exp(-r * T) * norm.cdf(d2)
    put = X * np.exp(-r * T) * norm.cdf(-d2) - P * norm.cdf(-d1)
    dc = norm.cdf(d1)
    return {"Call": call, "Put": put, "Delta_Call": dc, "Delta_Put": dc - 1,
            "Gamma": norm.pdf(d1) / (P * sigma * np.sqrt(T))}
