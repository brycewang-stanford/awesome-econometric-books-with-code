"""Shared helpers of the chapter scripts.

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``. The helpers below put other results in that shape, in
the order the do-files write them:

* ``scalars``: several numbers as one example (Stata ``pnum``);
* ``coef``: chosen coefficients of a model (Stata ``pcoef``);
* ``comp``: an ``sp.avg_comparisons`` / ``sp.avg_predictions`` table, terms
  ``est1, est2, ...`` with their standard errors.

``seven_dwarfs`` builds the book's ``seven_dwarfs_9`` (or another hour) with
the ticket season as two 0/1 columns, ``regular`` and ``value`` ("peak" is
the base level, as in R), so that formulas list the terms in R's order.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd

from cir_data import load


@dataclass
class Fit:
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None


def scalars(**values) -> Fit:
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def coef(model, terms: dict, nobs: bool = True) -> Fit:
    b = pd.Series({new: float(model.params[old]) for old, new in terms.items()})
    s = pd.Series({new: float(model.std_errors[old]) for old, new in terms.items()})
    return Fit(b, s, int(model.nobs) if nobs else None)


def comp(*tables) -> Fit:
    rows = pd.concat(tables, ignore_index=True)
    idx = [f"est{j}" for j in range(1, len(rows) + 1)]
    return Fit(pd.Series(rows["estimate"].to_numpy(float), index=idx),
               pd.Series(rows["std_error"].to_numpy(float), index=idx))


def seven_dwarfs(hour: Optional[int] = 9) -> pd.DataFrame:
    d = load("seven_dwarfs_train_2018")
    if hour is not None:
        d = d[d["wait_hour"] == hour]
    d = d.sort_values(["park_date", "wait_hour"]).reset_index(drop=True)
    d["regular"] = (d["park_ticket_season"] == "regular").astype(float)
    d["value"] = (d["park_ticket_season"] == "value").astype(float)
    return d


def q7(x, p):
    """R's default (type 7) quantile."""
    return float(np.quantile(np.asarray(x, float), p))


def ess(w) -> float:
    """Kish's effective sample size, ``halfmoon::ess``."""
    w = np.asarray(w, float)
    return float(w.sum() ** 2 / (w ** 2).sum())


def ntile(x, n: int) -> np.ndarray:
    """``dplyr::ntile``: bins of (almost) equal size by rank, the larger bins first."""
    x = np.asarray(x, float)
    r = np.empty(len(x), int)
    r[np.argsort(x, kind="stable")] = np.arange(1, len(x) + 1)
    size = len(x) / n
    n_larger = len(x) % n
    larger, smaller = int(np.ceil(size)), int(np.floor(size))
    thr = larger * n_larger
    bins = np.where(r <= thr, (r + larger - 1) / larger, (r - thr + smaller - 1) / smaller + n_larger)
    return np.floor(bins).astype(int)


def rcs(x, knots) -> np.ndarray:
    """Restricted cubic spline basis (Harrell; Stata ``mkspline, cubic``) without
    the linear term: columns h_1 ... h_{k-2}. With the linear term it spans the
    same space as R's ``splines::ns`` with the same knots."""
    x = np.asarray(x, float)
    t = np.asarray(knots, float)
    k = len(t)
    pos = lambda u: np.clip(u, 0, None) ** 3
    cols = []
    for j in range(k - 2):
        cols.append((pos(x - t[j]) - pos(x - t[k - 2]) * (t[k - 1] - t[j]) / (t[k - 1] - t[k - 2])
                     + pos(x - t[k - 1]) * (t[k - 2] - t[j]) / (t[k - 1] - t[k - 2])) / (t[k - 1] - t[0]) ** 2)
    return np.column_stack(cols)


def ns_knots(x, df: int):
    """Knots of ``splines::ns(x, df)``: the range and df - 1 type-7 quantiles."""
    x = np.asarray(x, float)
    inner = np.quantile(x, np.arange(1, df) / df)
    return np.concatenate([[x.min()], inner, [x.max()]])


def boot_draws(n: int, B: int, seed: int, name: str) -> np.ndarray:
    """Bootstrap resamples drawn once with NumPy (rows of indices), with the
    resample counts written to the cache as columns c1 ... cB so that the
    do-file refits the same resamples."""
    from cir_data import sim_path

    idx = np.random.default_rng(seed).integers(0, n, size=(B, n))
    counts = np.stack([np.bincount(i, minlength=n) for i in idx], axis=1)
    pd.DataFrame(counts, columns=[f"c{b}" for b in range(1, B + 1)]).to_csv(sim_path(name), index=False)
    return idx


def int_t(theta: float, se: float, b, s) -> dict:
    """``rsample::int_t``: bootstrap-t interval theta - q(z) se with z the
    standardized resampled estimates; ``estimate`` is their mean."""
    b, s = np.asarray(b, float), np.asarray(s, float)
    z = (b - theta) / s
    return dict(lower=theta - q7(z, 0.975) * se, estimate=b.mean(), upper=theta - q7(z, 0.025) * se)
