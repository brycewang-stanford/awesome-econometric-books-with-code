"""Put StatsPAI's results in the shape of the Stata export (Verbeek book).

``tools/compare.py`` compares an example term by term (by position, the
constant ``_cons`` apart) when it has ``params`` and ``std_errors``. The
helpers below name and order StatsPAI's estimates as the book-local Stata
helpers in ``stata/`` write them:

* ``scalars``: several plain numbers as one example (``pnum``);
* ``arima_fit``: ``sp.arima`` as ``parima`` exports ``arima``;
* ``arch_fit``: ``sp.garch`` as ``parch`` exports ``arch``.

(Adapted from ``books/tsay-financial-data-r/tsfit.py``.)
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


def arima_fit(r) -> Fit:
    """An ``sp.arima`` result in ``parima``'s order and names."""
    p, s = r.params, r.std_errors
    exog = [k for k in p.index if k in (r.exog_names or [])]
    groups = [
        ([k for k in p.index if k.startswith("ar.L")], "ar"),
        ([k for k in p.index if k.startswith("ma.L")], "ma"),
        ([k for k in p.index if k.startswith("ar.S.L")], "sar"),
        ([k for k in p.index if k.startswith("ma.S.L")], "sma"),
    ]
    keys, names = list(exog), list(exog)
    if "const" in p.index:
        keys.append("const"); names.append("_cons")
    for ks, prefix in groups:
        keys += ks
        names += [prefix + k.rsplit("L", 1)[1] for k in ks]
    b = [float(p[k]) for k in keys]
    se = [float(s[k]) for k in keys]
    sig = float(np.sqrt(p["sigma2"]))
    b.append(sig)
    se.append(float(s["sigma2"]) / (2 * sig))
    names.append("sig")
    return Fit(pd.Series(b, index=names), pd.Series(se, index=names), nobs=int(r.n))


def arch_fit(r) -> Fit:
    """An ``sp.garch`` result in Stata's order: mean (``_cons``), ARCHM,
    ARMA, then ARCH (``arch``, ``egarch``-type terms, ``garch``, ``_cons``),
    then ``lndfm2``."""
    p, s = r.params, r.std_errors
    out = []
    if "mu" in p.index:
        out.append(("_cons", p["mu"], s["mu"]))
    if "archm" in p.index:
        out.append(("ARCHM_sigma2", p["archm"], s["archm"]))
    out += [(f"ARMA_ar{k[3:-1]}", p[k], s[k]) for k in p.index if k.startswith("ar[")]
    model = getattr(r, "model", "garch")
    if model == "egarch":
        out += [(f"ARCH_earch{k[6:-1]}", p[k], s[k]) for k in p.index if k.startswith("theta[")]
        out += [(f"ARCH_earch_a{k[6:-1]}", p[k], s[k]) for k in p.index if k.startswith("gamma[")]
        out += [(f"ARCH_egarch{k[5:-1]}", p[k], s[k]) for k in p.index if k.startswith("beta[")]
    else:
        out += [(f"ARCH_arch{k[6:-1]}", p[k], s[k]) for k in p.index if k.startswith("alpha[")]
        out += [(f"ARCH_garch{k[5:-1]}", p[k], s[k]) for k in p.index if k.startswith("beta[")]
    out.append(("ARCH_cons", p["omega"], s["omega"]))
    if "nu" in p.index:
        nu, snu = float(p["nu"]), float(s["nu"])
        out.append(("lndfm2_cons", np.log(nu - 2), snu / (nu - 2)))
    names = [o[0] for o in out]
    return Fit(pd.Series([float(o[1]) for o in out], index=names),
               pd.Series([float(o[2]) for o in out], index=names), nobs=int(r.n))
