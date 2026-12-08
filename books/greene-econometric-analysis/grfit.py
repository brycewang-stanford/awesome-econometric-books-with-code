"""Put StatsPAI's results in the shape of the Stata export (Greene book).

``tools/compare.py`` compares an example term by term when it has
``params`` and ``std_errors``: by name when both sides use the same names,
otherwise by position with the constant apart. Most examples are StatsPAI
result objects compared as they are. The helpers below cover the rest:

* ``scalars``: several plain numbers as one example (Stata: ``pnum``);
* ``named``: a result's estimates renamed to the names the book-local Stata
  helper ``pall`` writes (``eq_name`` for every element of ``e(b)``), so
  that multi-equation models are matched by name;
* ``Fit``: any table of estimates and standard errors.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping, Optional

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


# StatsPAI has called the constant ``const``, ``_cons`` and (from 1.48.0)
# ``Intercept``, alone or after an equation name (``I1:Intercept``).
CONST = ("Intercept", "const", "_cons")


def is_const(name: str) -> bool:
    return str(name).rpartition(":")[2] in CONST


def key(index, name: str) -> str:
    """``name`` in ``index``, or the same constant under another spelling."""
    if name in index:
        return name
    pre, sep, last = name.rpartition(":")
    if last in CONST:
        for c in CONST:
            if pre + sep + c in index:
                return pre + sep + c
    raise KeyError(name)


def scalars(**values) -> Fit:
    """Several numbers as one example: name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def named(res, mapping: Mapping[str, str], nobs: Optional[int] = None) -> Fit:
    """``res``'s estimates as ``{StatsPAI name: Stata name}``, in that order."""
    p = pd.Series(res.params, dtype=float)
    s = pd.Series(res.std_errors, dtype=float)
    keys = list(mapping)
    out_p = pd.Series([float(p[key(p.index, k)]) for k in keys], index=[mapping[k] for k in keys])
    out_s = pd.Series([float(s[key(s.index, k)]) for k in keys], index=[mapping[k] for k in keys])
    if nobs is None:
        nobs = getattr(res, "nobs", None) or getattr(res, "n_obs", None)
    return Fit(out_p, out_s, None if nobs is None else int(nobs))


def table(b: Mapping[str, float], se: Optional[Mapping[str, float]] = None,
          nobs: Optional[int] = None) -> Fit:
    """A Fit from two dicts (standard errors 0 when not given)."""
    p = pd.Series({k: float(v) for k, v in b.items()})
    s = pd.Series({k: float((se or {}).get(k, 0.0)) for k in b})
    return Fit(p, s, nobs)


def system(res, nobs: Optional[int] = None) -> Fit:
    """A system result (``sp.sureg``, ``sp.three_sls``: terms ``eq:name``) as
    ``pall`` exports it after ``sureg`` / ``reg3`` (``eq_name``)."""
    p = pd.Series(res.params, dtype=float)
    s = pd.Series(res.std_errors, dtype=float).reindex(p.index)
    idx = [(str(k).rpartition(":")[0] + ":_cons" if is_const(k) else str(k)).replace(":", "_", 1)
           for k in p.index]
    n = nobs if nobs is not None else getattr(res, "n_obs", None)
    return Fit(pd.Series(p.to_numpy(), index=idx), pd.Series(s.to_numpy(), index=idx),
               None if n is None else int(n))


def gmm_fit(res) -> Fit:
    """An ``sp.xtabond`` / ``sp.xtdpdsys`` result (its ``detail`` table)."""
    t = res.detail.set_index("variable")
    return Fit(t["coefficient"], t["se"], int(res.model_info["n_obs"]))


def margins_fit(m) -> Fit:
    """An ``sp.margins`` table as ``margins, dydx(*) post`` exports it (``pex``)."""
    t = m.set_index("variable")
    col = "dy/dx" if "dy/dx" in t.columns else t.columns[0]
    return Fit(t[col].astype(float), t["se"].astype(float))


def frontier_fit(res, depvar: str) -> Fit:
    """An ``sp.frontier`` result as ``pall`` exports Stata's ``frontier``:
    ``<depvar>_<x>``, ``<depvar>__cons``, then ``lnsig2v__cons`` and
    ``lnsig2u__cons`` (2 ln sigma, so twice the estimate and its SE)."""
    p = pd.Series(res.params, dtype=float)
    s = pd.Series(res.std_errors, dtype=float)
    b, se = {}, {}
    for k in p.index:
        if k in CONST:
            name = f"{depvar}__cons"
        elif k in ("ln_sigma_u", "ln_sigma_v"):
            continue
        else:
            name = f"{depvar}_{k}"
        b[name], se[name] = p[k], s[k]
    for k, name in (("ln_sigma_v", "lnsig2v__cons"), ("ln_sigma_u", "lnsig2u__cons")):
        b[name], se[name] = 2 * p[k], 2 * s[k]
    return table(b, se, int(getattr(res, "nobs", 0)) or None)
