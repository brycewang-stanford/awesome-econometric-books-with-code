"""Diagnosis helpers for the Blair, Coppock and Humphreys port.

``tools/compare.py`` compares an example term by term when it has
``params`` and ``std_errors``. A diagnosis is several numbers (bias, RMSE,
power, coverage, mean standard error, mean estimate), so it is returned as a
``Fit`` with those names as terms; the do-files export the same names with
``pdiag``. ``one(result, term)`` keeps one coefficient of a fit whose other
terms are fixed effects (the do-files' ``pterm``).

Every estimate comes from StatsPAI; this module only loops over the
simulated data sets and averages, as DeclareDesign's ``diagnose_design``
does with its default diagnosands.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Optional

import numpy as np
import pandas as pd


@dataclass
class Fit:
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None

    def summary(self) -> str:
        t = pd.DataFrame({"value": self.params, "se": self.std_errors})
        return t.to_string() + (f"\nN = {self.nobs}" if self.nobs is not None else "")

    def __repr__(self) -> str:
        return self.summary()


def scalars(**values) -> Fit:
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def one(res, term: str, name: Optional[str] = None) -> Fit:
    """One coefficient (estimate and standard error) of a StatsPAI fit."""
    name = name or term
    return Fit(pd.Series({name: float(res.params[term])}), pd.Series({name: float(res.std_errors[term])}),
               int(res.nobs))


def from_regress(res, term: str):
    """(estimate, s.e., p, CI low, CI high) of one term of an ``sp.regress`` fit."""
    ci = res.conf_int()
    return (float(res.params[term]), float(res.std_errors[term]), float(res.pvalues[term]),
            float(ci.loc[term].iloc[0]), float(ci.loc[term].iloc[1]))


def from_causal(res):
    """(estimate, s.e., p, CI low, CI high) of a StatsPAI ``CausalResult``."""
    lo, hi = res.ci
    return float(res.estimate), float(res.se), float(res.pvalue), float(lo), float(hi)


def diagnose(sims: pd.DataFrame, fn: Callable[[pd.DataFrame], tuple], inq: str = "inq",
             subset: Optional[Callable[[pd.DataFrame], pd.Series]] = None) -> Fit:
    """DeclareDesign's default diagnosands over the ``sim`` groups of ``sims``.

    ``fn(d)`` returns (estimate, s.e., p, CI low, CI high) for one simulated
    data set; the inquiry is the column ``inq`` (constant within a sim).
    Diagnosands: bias = mean(est - inq), rmse, power = share p <= 0.05,
    coverage = share of CIs containing inq, mean_se, mean_est.
    """
    rows = []
    for _, d in sims.groupby("sim", sort=True):
        target = float(d[inq].iloc[0])
        if subset is not None:
            d = d[subset(d)]
        rows.append((*fn(d), target))
    r = pd.DataFrame(rows, columns=["est", "se", "p", "lo", "hi", "inq"]).dropna()
    err = r.est - r.inq
    return scalars(bias=err.mean(), rmse=np.sqrt((err ** 2).mean()), power=(r.p <= 0.05).mean(),
                   coverage=((r.lo <= r.inq) & (r.inq <= r.hi)).mean(), mean_se=r.se.mean(),
                   mean_est=r.est.mean())
