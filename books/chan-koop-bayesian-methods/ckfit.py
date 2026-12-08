"""Small helpers shared by the chapter scripts of this port."""

from __future__ import annotations

import pandas as pd


class Est:
    """A set of estimates with standard errors, in the form tools/compare.py reads."""

    def __init__(self, params, std_errors, nobs=None):
        self.params = pd.Series(params, dtype=float)
        self.std_errors = pd.Series(std_errors, dtype=float).reindex(self.params.index)
        self.nobs = nobs

    def __repr__(self) -> str:
        return pd.DataFrame({"estimate": self.params, "se": self.std_errors}).to_string()


def lags(d: pd.DataFrame, var: str, p: int, prefix: str | None = None) -> pd.DataFrame:
    """Add columns <prefix>1 ... <prefix>p with the lags of var."""
    d = d.copy()
    for k in range(1, p + 1):
        d[f"{prefix or var}{k}"] = d[var].shift(k)
    return d


class MC:
    """Posterior means and their Monte Carlo s.e. of a StatsPAI Bayesian fit,
    renamed (and ordered) as Stata names the same parameters.

    ``names`` maps a StatsPAI parameter name to the Stata one; parameters not
    in it are left out.
    """

    def __init__(self, res, names: dict, nobs=None):
        mcse = res.tidy().set_index("term")["mcse"]
        self.params = pd.Series({st: float(res.params[sp]) for sp, st in names.items()})
        self.std_errors = pd.Series({st: float(res.std_errors[sp]) for sp, st in names.items()})  # posterior s.d.
        self.mcse = pd.Series({st: float(mcse[sp]) for sp, st in names.items()})
        self.nobs = nobs if nobs is not None else getattr(res, "n_obs", None)

    def tidy(self) -> pd.DataFrame:
        return pd.DataFrame({"term": self.mcse.index, "mcse": self.mcse.to_numpy()})

    def __repr__(self) -> str:
        return pd.DataFrame({"posterior mean": self.params, "MCSE": self.mcse}).to_string()
