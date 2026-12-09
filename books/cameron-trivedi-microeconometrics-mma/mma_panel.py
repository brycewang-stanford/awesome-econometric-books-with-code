"""Panel helpers for Chapters 21-24.

* ``boot_panel``: the resample of whole panels with the shared frequency
  weights of ``mma_sim.py``; a panel drawn k times enters as k panels (new
  identifiers ``id * 1000 + copy``, Stata's ``idcluster()``).
* ``re_parts``: an ``sp.xtpoisson`` fit (gamma random effects, Stata's
  ``xtpoisson, re``) as the do-files export it: the coefficients, and
  ln alpha with its standard error and the log likelihood.
"""
import numpy as np
import pandas as pd
from mmafit import Fit, scalars


def boot_panel(data, weights, id="id"):
    """The resampled panel data: each copy of a panel gets a new id."""
    rep = data.loc[data.index.repeat(np.asarray(weights, dtype=int))].copy()
    copy = rep.groupby(level=0).cumcount() + 1
    rep[id] = rep[id] * 1000 + copy.to_numpy()
    return rep.reset_index(drop=True)


def re_parts(res, x):
    """The coefficients (``x`` and ``_cons``) and the auxiliary numbers of ``sp.xtpoisson``."""
    names = list(x) + ["_cons"]
    p, se = res.params, res.std_errors
    fit = Fit(p[names], se[names], int(res.nobs))
    aux = scalars(ln_alpha=p["lnalpha"], se_ln_alpha=se["lnalpha"], ll=res.diagnostics["Log-Likelihood"])
    return fit, aux
