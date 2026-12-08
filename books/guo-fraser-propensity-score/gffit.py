"""Helpers shared by the chapter scripts of Guo and Fraser, *Propensity Score Analysis*.

``Fit`` holds several named numbers as one example, so that ``tools/compare.py``
can compare them term by term with the Stata reference run (``pnum`` in the
do-files writes the same names).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd
import statspai as sp
from statspai.output.tab import association_tests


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


def merge(*fits: Fit) -> Fit:
    p = pd.concat([f.params for f in fits])
    s = pd.concat([f.std_errors for f in fits])
    return Fit(p, s)


def ttest_fit(r, tag: str = "") -> Fit:
    """``sp.ttest`` two-sample result as Stata's r(mu_1) - r(mu_2) and r(t)."""
    return scalars(**{f"diff{tag}": r.estimate, f"t{tag}": r.statistic})


def chi2(data: pd.DataFrame, row: str, col: str) -> float:
    """Pearson chi2 of ``tab row col, chi2`` from StatsPAI's cross tabulation."""
    counts = sp.tab(data, row, col, output="dataframe", margins=False, labels=False)
    return float(association_tests(counts)["chi2"])


def chi2_fit(data: pd.DataFrame, rows, col: str, tag: str = "") -> Fit:
    """One chi2 statistic per row variable (``tab x col, chi2`` for each x).

    Tables with fewer than two rows or columns have no chi2 (Stata prints none) and are skipped.
    """
    out = {}
    for r in rows:
        x = data[[r, col]].dropna()
        if x[r].nunique() >= 2 and x[col].nunique() >= 2:
            out[f"chi2_{r}{tag}"] = chi2(data, r, col)
    return scalars(**out)


def effect(r, name: str = "effect") -> Fit:
    """A one-number causal estimate (``sp.match``, ``sp.psmatch2``) with its SE and N."""
    est = float(np.asarray(getattr(r, "estimate"))) if hasattr(r, "estimate") else float(r.params.iloc[0])
    se = float(np.asarray(getattr(r, "se"))) if hasattr(r, "se") else float(r.std_errors.iloc[0])
    n = getattr(r, "nobs", None) or getattr(r, "n_obs", None)
    return Fit(pd.Series({name: est}), pd.Series({name: se}), int(n) if n is not None else None)


def et_fit(r, y: str) -> Fit:
    """``sp.etregress`` result in the names of Stata's ``etregress`` (``pall`` in the do-files):
    outcome equation ``y:x``, treatment equation ``d:x``, ``athrho`` and ``lnsig``."""
    p, s = r.params.copy(), r.std_errors.copy()
    ren = {}
    for k in p.index:
        if ":" in k or k in ("athrho",):
            ren[k] = k
        elif k == "lnsigma":
            ren[k] = "lnsig"
        else:
            ren[k] = f"{y}:{k}"
    p.index = [ren[k] for k in p.index]
    s.index = [ren[k] for k in s.index]
    return Fit(p, s, int(r.nobs))


def mi_pool(datasets, estimator, **kwargs):
    """Rubin's rules over externally imputed data sets with ``sp.mi_estimate``.

    StatsPAI pools only a ``MICEResult`` from its own ``sp.mice``; the book's 50
    imputations were made elsewhere, so they are wrapped in a ``MICEResult`` by hand.
    """
    from statspai.imputation.mice import MICEResult
    mr = MICEResult(imputed_datasets=list(datasets), n_imputations=len(datasets), n_obs=len(datasets[0]),
                    n_missing={}, variables_imputed=[], methods={}, convergence=None)
    return sp.mi_estimate(mr, estimator, **kwargs)


def coefs(fits: dict, term: str) -> Fit:
    """The coefficient of ``term`` (and its SE) from several fits, one term per fit."""
    return Fit(pd.Series({k: float(f.params[term]) for k, f in fits.items()}),
               pd.Series({k: float(f.std_errors[term]) for k, f in fits.items()}))


def renamed(r, mapping=None, fn=None) -> Fit:
    """A fit with its terms renamed (a dict, or a function of the name)."""
    p, s = r.params.copy(), r.std_errors.copy()
    names = [(mapping or {}).get(k, fn(k) if fn else k) for k in p.index]
    p.index, s.index = names, names
    return Fit(p, s, int(r.nobs) if getattr(r, "nobs", None) is not None else None)
