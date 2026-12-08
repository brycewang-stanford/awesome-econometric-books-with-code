"""Helpers shared by the chapter scripts of Thompson, *Bayesian Analysis with Stata*."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd
import statspai as sp


@dataclass
class Fit:
    """Named numbers in the shape ``tools/compare.py`` reads (params, std_errors)."""
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None

    def summary(self) -> str:
        t = pd.DataFrame({"value": self.params, "se": self.std_errors})
        return t.to_string() + (f"\nN = {self.nobs}" if self.nobs is not None else "")

    def __repr__(self) -> str:
        return self.summary()


def scalars(**values) -> Fit:
    """Several numbers as one example: name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def chain_stats(x) -> Fit:
    """Mean, sd and the 2.5%, 50% and 97.5% quantiles of one chain, from
    ``sp.mcmc_summary`` (coda's definitions: sd with n - 1, R type-7
    quantiles). The do-files compute the same with ``pchain``."""
    s = sp.mcmc_summary(np.asarray(x, dtype=float), quantiles=(0.025, 0.5, 0.975)).iloc[0]
    return scalars(mean=s["mean"], sd=s["sd"], q025=s["q2.5"], q50=s["q50"], q975=s["q97.5"])


def grid_posterior(grid, logp) -> Fit:
    """Mean and sd of a posterior evaluated on an equally spaced grid (the
    book's ``integ`` step, written as normalised sums)."""
    grid = np.asarray(grid, float)
    w = np.exp(np.asarray(logp, float) - np.nanmax(logp))
    w = np.where(np.isfinite(w), w, 0.0)
    w /= w.sum()
    m = (w * grid).sum()
    return scalars(mean=m, sd=np.sqrt((w * (grid - m) ** 2).sum()))


def meglm_fixed(m) -> Fit:
    """Fixed effects (constant last, Stata's order) of a ``sp.multilevel`` GLMM."""
    b = pd.Series(m.params, dtype=float)
    se = pd.Series(m.bse, dtype=float).reindex(b.index)
    order = [t for t in b.index if t != "_cons"] + ["_cons"]
    return Fit(b[order], se[order], int(m.n_obs))


def mcse(res) -> dict:
    """Monte Carlo standard errors of a Bayesian fit's posterior means: the
    ``mcse`` column of ``tidy()`` when there is one, else coda's time-series
    standard error from ``sp.mcmc_summary``."""
    t = res.tidy()
    if "mcse" in t:
        return dict(zip(t["term"], t["mcse"].astype(float)))
    s = sp.mcmc_summary(res)
    return dict(zip(s.index, s["ts_se"].astype(float)))


def re_variance(m, name: str = "var") -> Fit:
    """The random-effect variance of a ``sp.multilevel`` GLMM and its
    standard error (``variance_components``, ``variance_components_se``)."""
    vc = m.variance_components
    key = next(iter(vc))
    se = getattr(m, "variance_components_se", None) or {}
    v = float(np.ravel(vc[key])[0])
    s = float(np.ravel(se[key])[0]) if key in se else float("nan")
    return scalars(**{name: v, f"se_{name}": s})
