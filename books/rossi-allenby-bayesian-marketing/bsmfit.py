"""Helpers shared by the chapter scripts of the Rossi, Allenby & McCulloch port.

``vec`` and ``Fit`` wrap plain numbers so that ``tools/compare.py`` compares
them term by term; ``q7`` gives R's default (type 7) quantiles; ``mc`` picks
and renames the posterior summaries of a Bayesian fit for the comparison
within Monte Carlo error (``PARITY_MCMC``); ``simfile`` is where a chapter
script writes simulated data for the Stata run.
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


def vec(values: dict, se: Optional[dict] = None, nobs: Optional[int] = None) -> Fit:
    """Named numbers (and optional standard errors) as one comparable result."""
    b = pd.Series({k: float(v) for k, v in dict(values).items()})
    s = pd.Series({k: float(dict(se)[k]) for k in b.index}) if se is not None else pd.Series(0.0, index=b.index)
    return Fit(b, s, nobs)


def q7(data: pd.DataFrame, columns, probs=(0, 0.25, 0.5, 0.75, 1)) -> Fit:
    """R ``quantile()`` (type 7) of each column: terms ``<col>_q<100 p>``."""
    out = {}
    for c in columns:
        x = data[c].astype(float).to_numpy()
        for p in probs:
            out[f"{c}_q{int(round(100 * p))}"] = np.quantile(x, p, method="linear")
    return vec(out)


@dataclass
class MCFit:
    """Posterior means of selected parameters, under the Stata names."""
    params: pd.Series
    std_errors: pd.Series  # posterior standard deviations
    mcse: dict
    nobs: Optional[int] = None


def mc(res, names: dict) -> tuple[MCFit, dict]:
    """``names = {statspai_name: stata_name}``: the posterior means and MCSEs of
    those parameters of ``res``, renamed, in that order. Returns the result and
    the MCSE dict for ``PARITY_MCMC``."""
    tidy = res.tidy().set_index("term")
    b = pd.Series({new: float(res.params[old]) for old, new in names.items()})
    sd = pd.Series({new: float(res.std_errors[old]) for old, new in names.items()})
    se = {new: float(tidy.loc[old, "mcse"]) for old, new in names.items()}
    return MCFit(b, sd, se, int(getattr(res, "n_obs", 0)) or None), se


def simfile(name: str):
    """Path of a simulated data set in the data cache (read by the do-files)."""
    from bsm_data import CACHE

    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    return out / f"{name}.csv"
