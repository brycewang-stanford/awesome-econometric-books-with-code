"""Duration-model helpers for Chapters 17-19.

* ``sts_columns``: Stata's ``sts gen`` columns (Kaplan-Meier survivor with
  log-log bounds, Nelson-Aalen cumulative hazard and its s.e., d/n) from
  ``sp.survival.kaplan_meier``.
* ``hazard_form``: the proportional-hazard coefficients of ``streg, nohr``
  from an ``sp.survreg`` (accelerated failure time) fit.
* ``ph_parts``: an ``sp.survreg(metric="ph", frailty=...)`` fit as the
  do-files export ``streg ..., nohr frailty()``: the coefficients, then
  ln p and ln theta with their standard errors.
"""
import numpy as np
import pandas as pd
import statspai as sp
from mmafit import Fit, scalars


def sts_columns(data, duration, event, group=None):
    """Per-observation K-M survivor (log-log bounds, Stata's default),
    Nelson-Aalen cumulative hazard and d/n, as Stata's ``sts gen``."""
    out = pd.DataFrame(index=data.index)
    groups = [(None, data)] if group is None else list(data.groupby(group))
    for _, part in groups:
        km = sp.survival.kaplan_meier(part, duration=duration, event=event)
        tab = km.survival_table.set_index("time")
        tab = tab[tab.index > 0]
        dn = tab.n_event / tab.n_risk
        tab["na"] = tab.cumhaz              # Nelson-Aalen and its Aalen s.e. (StatsPAI 1.48.0)
        tab["na_se"] = tab.cumhaz_se
        tab["h"] = dn
        # step functions, carried forward to censoring times without failures
        # (and, as Stata does, past S = 0 for the confidence bounds); the
        # hazard contribution d/n is missing at times without failures.
        t = part[duration]
        tab = tab.reindex(np.union1d(tab.index, t.unique())).ffill()
        # before the first failure S = 1 and H = 0 (the bounds stay missing)
        tab = tab.fillna({"survival": 1.0, "na": 0.0, "na_se": 0.0})
        tab["h"] = tab.h.where(tab.index.isin(dn.index[dn > 0]))
        for col, src in [("surv", "survival"), ("lbsurv", "ci_lower"), ("ubsurv", "ci_upper"),
                         ("cumhaz", "na"), ("na_se", "na_se"), ("haz", "h")]:
            out.loc[part.index, col] = tab[src].reindex(t).to_numpy()
    return out


def column_summary(col):
    return scalars(mean=col.mean(), sd=col.std(ddof=1), min=col.min(), max=col.max())


def at_times(data, duration, col, times, fun):
    """The step function at t: min (survivor) or max (cumulative hazard) over
    observations with duration <= t."""
    return scalars(**{f"t{t}": getattr(col[data[duration] <= t], fun)() for t in times})


def _rename_cons(obj):
    m = {"Intercept": "_cons", "const": "_cons"}
    return obj.rename(m) if isinstance(obj, pd.Series) else obj.rename(index=m, columns=m)


def hazard_form(aft, xlist, n, weibull):
    """Proportional-hazard coefficients from a survreg (AFT) fit: beta =
    -gamma (exponential) or -gamma/sigma (Weibull, shape p = 1/sigma), the
    covariance by the delta method. Returns the Fit and, for the Weibull,
    (ln p, its s.e.)."""
    g, V = _rename_cons(aft.params), _rename_cons(aft.vcov())
    cols = list(xlist) + ["_cons"]
    if not weibull:
        return Fit(-g[cols], pd.Series(np.sqrt(np.diag(V.loc[cols, cols])), index=cols), n), None
    ls = g["log(sigma)"]
    J = np.zeros((len(cols), len(cols) + 1))
    J[:, :-1] = -np.exp(-ls) * np.eye(len(cols))
    J[:, -1] = g[cols].to_numpy() * np.exp(-ls)
    Vb = J @ V.loc[cols + ["log(sigma)"], cols + ["log(sigma)"]].to_numpy() @ J.T
    return (Fit(-g[cols] * np.exp(-ls), pd.Series(np.sqrt(np.diag(Vb)), index=cols), n),
            (-ls, aft.std_errors["log(sigma)"]))


def ph_parts(res, xlist, n):
    """Coefficients (``xlist`` and ``_cons``) and the ancillary parameters of a PH ``sp.survreg`` fit."""
    p, se = _rename_cons(res.params), _rename_cons(res.std_errors)
    cols = list(xlist) + ["_cons"]
    aux = {}
    if "ln_p" in p.index:
        aux.update(ln_p=p["ln_p"], se_ln_p=se["ln_p"])
    if "log(theta)" in p.index:
        aux.update(ln_the=p["log(theta)"], se_ln_the=se["log(theta)"])
    return Fit(p[cols], se[cols], n), scalars(**aux)
