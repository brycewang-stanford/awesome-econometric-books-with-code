"""Put StatsPAI's results in the shape of the Stata export (Pfaff book).

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``. ``Fit`` wraps numbers that are not one model; ``scalars``
makes one example of several named numbers (no standard errors), in the order
the book-local Stata helper ``pnum`` writes them.

Term names avoid ``alpha`` and ``rho``: ``compare.py`` sets those aside as
auxiliary parameters.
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


def fit(params, se, names, nobs=None) -> Fit:
    return Fit(pd.Series(np.asarray(params, float), index=names),
               pd.Series(np.asarray(se, float), index=names), nobs)


def reg(res, names=None) -> Fit:
    """An ``sp.regress`` result in the order of the Stata command, constant last
    (named ``const``)."""
    p, s = res.params, res.std_errors
    cons = [k for k in p.index if k in ("Intercept", "const", "_cons")]
    names = names or [k for k in p.index if k not in cons]
    keys = list(names) + cons
    idx = list(names) + ["const"] * len(cons)
    return Fit(pd.Series(p[keys].to_numpy(float), index=idx), pd.Series(s[keys].to_numpy(float), index=idx),
               int(getattr(res, "nobs", getattr(res, "n_obs", 0)) or 0) or None)


def var_eq(v, eq) -> Fit:
    """One equation of an ``sp.var`` result in Stata's order: L1..Lp of each
    variable, then the exogenous terms (``_trend``), then ``_cons``."""
    names = [f"L{l}.{x}" for x in v.var_names for l in range(1, v.lags + 1)]
    extra = [k.split(":", 1)[1] for k in v.params.index
             if k.startswith(f"{eq}:") and k.split(":", 1)[1] not in names + ["_cons"]]
    keys = [f"{eq}:{n}" for n in names + extra] + [f"{eq}:_cons"] * (f"{eq}:_cons" in v.params.index)
    idx = names + extra + ["const"] * (f"{eq}:_cons" in v.params.index)
    return Fit(pd.Series(v.params[keys].to_numpy(float), index=idx),
               pd.Series(v.std_errors[keys].to_numpy(float), index=idx), nobs=int(v.n_obs))


def table_scalars(df, key_cols, val_cols) -> Fit:
    out = {}
    for _, r in df.iterrows():
        key = "_".join(str(r[c]) for c in key_cols)
        for c in val_cols:
            out[f"{c}_{key}"] = r[c]
    return scalars(**out)


def vec_eq(v, eq) -> Fit:
    """One VECM equation in Stata's order: L._ce*, lagged differences variable
    by variable, _trend, _cons."""
    t = v.coefs[eq]
    ce = [k for k in t.index if k.startswith("L._ce")]
    diffs = [k for x in v.var_names for k in t.index if k.endswith(f"D.{x}")]
    lag = lambda k: int(k.split("D.")[0][1:] or 1)
    names = ce + sorted(diffs, key=lambda k: (v.var_names.index(k.split(".")[1]), lag(k))) \
        + [k for k in ("_trend",) if k in t.index]
    keys = names + [k for k in ("_cons",) if k in t.index]
    idx = names + ["const"] * (len(keys) - len(names))
    return Fit(pd.Series(t.coef[keys].to_numpy(), index=idx), pd.Series(t.se[keys].to_numpy(), index=idx),
               nobs=int(v.n_obs))


def vec_beta(v) -> Fit:
    """The free elements of the cointegrating vectors, as Stata's e(b) lists them."""
    b, s = v.beta, v.beta_se
    keys = [(ce, r) for ce in b.columns for r in b.index if np.isfinite(s.loc[r, ce]) and s.loc[r, ce] > 0]
    idx = [f"{ce}_{r}" for ce, r in keys]
    return Fit(pd.Series([b.loc[r, ce] for ce, r in keys], index=idx),
               pd.Series([s.loc[r, ce] for ce, r in keys], index=idx), nobs=int(v.n_obs))
