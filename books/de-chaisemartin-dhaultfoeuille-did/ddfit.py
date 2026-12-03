"""Put StatsPAI results in the shape of the Stata export of this book.

``tools/compare.py`` compares an example term by term (by position) when it
has ``params`` and ``std_errors``. The helpers below wrap the results that
are not regression models, in the order the book-local Stata helpers write
them (``stata/pnum.ado``, ``pvars.ado``, ``pbv.ado``, ``ptwfw.ado``):

* ``scalars``: several numbers as one example (Stata ``pnum``);
* ``coef``: chosen coefficients of a regression (Stata ``pvars``);
* ``table``: rows of an event-study table, estimate and standard error
  (Stata ``pbv`` on ``e(b)`` and ``e(V)``);
* ``twfw``: an ``sp.twowayfeweights`` result (Stata ``ptwfw``);
* ``dcdh``: an ``sp.did_multiplegt_dyn`` result in the order of
  ``did_multiplegt_dyn``'s ``e(b)``: effects, placebos, then the average
  total effect.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Sequence

import numpy as np
import pandas as pd


@dataclass
class Fit:
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None


def scalars(**values) -> Fit:
    """Several numbers as one example: term name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def coef(model, terms, nobs: bool = True) -> Fit:
    """The coefficients ``terms`` (a list, or StatsPAI name -> exported name)
    of a model with their standard errors, then N."""
    if not isinstance(terms, dict):
        terms = {t: t for t in terms}
    b = pd.Series({new: float(model.params[old]) for old, new in terms.items()})
    s = pd.Series({new: float(model.std_errors[old]) for old, new in terms.items()})
    return Fit(b, s, int(model.nobs) if nobs else None)


def table(df: pd.DataFrame, key: str, keys: Sequence, est: str = "att", se: str = "se",
          names: Optional[Sequence[str]] = None, nobs: Optional[int] = None) -> Fit:
    """The rows of ``df`` whose column ``key`` takes the values ``keys``, in
    that order: estimate and standard error."""
    rows = df.set_index(key).loc[list(keys)]
    idx = list(names) if names is not None else [str(k) for k in keys]
    return Fit(pd.Series(rows[est].to_numpy(dtype=float), index=idx),
               pd.Series(rows[se].to_numpy(dtype=float), index=idx), nobs)


def averages(es: pd.DataFrame, V: np.ndarray, key: str = "relative_time",
             est: str = "att") -> tuple[float, float, float, float]:
    """csdid's ``Pre_avg`` and ``Post_avg``: the means of the pre- and
    post-treatment event-study estimates and their standard errors."""
    t = es[key].to_numpy()
    out = []
    for mask in (t < 0, t >= 0):
        w = mask / mask.sum()
        out += [float(w @ es[est].to_numpy()), float(np.sqrt(w @ V @ w))]
    return tuple(out)


def twfw(res) -> Fit:
    """An ``sp.twowayfeweights`` result in the order of ``stata/ptwfw.ado``."""
    mi = res.model_info
    vals = {"beta": mi["beta"]}
    ot = mi.get("other_treatments") or {}
    blocks = [("", mi)] if not ot else [("1", mi)] + [(str(j + 2), v) for j, v in enumerate(ot.values())]
    for sfx, m in blocks:
        vals[f"npos{sfx}"] = m["n_positive"]
        vals[f"spos{sfx}"] = m["sum_positive"]
        vals[f"nneg{sfx}"] = m["n_negative"]
        vals[f"sneg{sfx}"] = m["sum_negative"]
    for k, name in (("sigma_fe", "sigma_fe"), ("sigma_fe_2", "sigma_fe2")):
        v = mi.get(k)
        if v is not None and np.isfinite(v):
            vals[name] = v
    rw = mi.get("random_weights")
    if rw is not None and len(rw):
        for var, row in rw.iterrows():
            vals[f"rw_{var}_b"] = row["coef"]
            vals[f"rw_{var}_se"] = row["se"]
            vals[f"rw_{var}_t"] = row["t"]
            vals[f"rw_{var}_corr"] = row["correlation"]
    return scalars(**vals)


def dcdh(res, effects: int, placebos: int, average: bool = True) -> Fit:
    """An ``sp.did_multiplegt_dyn`` result as ``did_multiplegt_dyn``'s
    ``e(b)``: ``Effect_1 .. Effect_k`` (horizons 0 .. k-1), ``Placebo_1 ..
    Placebo_p`` (horizons -1 .. -p), and ``Av_tot_eff``."""
    det = res.detail.set_index("horizon")
    b, s = {}, {}
    for k in range(1, effects + 1):
        b[f"Effect_{k}"], s[f"Effect_{k}"] = det.loc[k - 1, "delta_l"], det.loc[k - 1, "se"]
    for k in range(1, placebos + 1):
        b[f"Placebo_{k}"], s[f"Placebo_{k}"] = det.loc[-k, "delta_l"], det.loc[-k, "se"]
    if average:
        b["Av_tot_eff"], s["Av_tot_eff"] = res.estimate, res.se
    return Fit(pd.Series(b, dtype=float), pd.Series(s, dtype=float))


def placebo_condition(res) -> float:
    """Ratio of the largest to the smallest eigenvalue of the placebos'
    covariance (Stata ``matrix symeigen`` on ``didmgt_Var_Placebo``)."""
    V = res.model_info["event_study_vcov"]
    h = np.asarray(V.index)
    P = V.to_numpy()[np.ix_(h < 0, h < 0)]
    ev = np.linalg.eigvalsh(P)
    return float(ev.max() / ev.min())
