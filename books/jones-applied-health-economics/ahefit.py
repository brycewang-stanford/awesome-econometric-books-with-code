"""Put StatsPAI's results in the shape of the Stata export (copied from the Murnane–Willett port).

``tools/compare.py`` compares an example term by term when it has
``params`` and ``std_errors``. The helpers below wrap the results that are
not models, in the order the book-local Stata helpers in ``stata/`` write
them:

* ``summ``: ``summarize`` of several variables (``psumm``);
* ``scalars``: several named numbers (``pnum``);
* ``vec``: a vector, terms ``v1, v2, ...`` (``pmat``);
* ``tst``: a test, terms ``stat, df, p`` (``ptest``);
* ``lc``: one ``sp.lincom`` / ``sp.nlcom`` result, term ``est`` (``plc``);
* ``mg``: an ``sp.margins`` table, terms ``m1, m2, ...`` in row order (``pmg``).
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


def summ(data: pd.DataFrame, variables, weights=None) -> Fit:
    """``summarize``: per variable mean (sd), min, max, N; with ``weights``
    the ``[aw=]`` mean and standard deviation."""
    b, se = {}, {}
    for v in variables:
        x = pd.to_numeric(data[v], errors="coerce")
        keep = x.notna()
        x = x[keep].to_numpy(float)
        if weights is None:
            m, s = x.mean(), x.std(ddof=1)
        else:
            w = np.asarray(weights, float)[keep.to_numpy()]
            w = w * len(w) / w.sum()
            m = np.sum(w * x) / len(x)
            s = np.sqrt(np.sum(w * (x - m) ** 2) / (len(x) - 1))
        b[f"mean_{v}"], se[f"mean_{v}"] = float(m), float(s)
        for k, val in (("min", x.min()), ("max", x.max()), ("N", len(x))):
            b[f"{k}_{v}"], se[f"{k}_{v}"] = float(val), 0.0
    return Fit(pd.Series(b), pd.Series(se))


def scalars(**values) -> Fit:
    """Several numbers as one example: term name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def vec(values) -> Fit:
    v = np.asarray(values, float).ravel()
    idx = [f"v{j}" for j in range(1, len(v) + 1)]
    return Fit(pd.Series(v, index=idx), pd.Series(0.0, index=idx))


def tst(stat, df, p) -> Fit:
    """A test statistic with its degrees of freedom and p-value."""
    return scalars(stat=stat, df=df, p=p)


def test_dict(res: dict) -> Fit:
    """An ``sp.test`` / ``sp.estat`` dictionary as ``ptest`` writes it."""
    df = res.get("df", res.get("df_num", res.get("df1")))
    if isinstance(df, (tuple, list)):
        df = df[0]
    return tst(res["statistic"], df, res.get("pvalue", res.get("p_value")))


def lc(res) -> Fit:
    return Fit(pd.Series({"est": res["estimate"]}), pd.Series({"est": res["se"]}))


def mg(table: pd.DataFrame, col: Optional[str] = None) -> Fit:
    if col is None:
        col = next(c for c in ("margin", "dy/dx", "dydx", "estimate", "effect", "contrast", "coef")
                   if c in table.columns)
    sec = next(c for c in ("se", "std_err", "Std. Err.", "std_error") if c in table.columns)
    idx = [f"m{j}" for j in range(1, len(table) + 1)]
    return Fit(pd.Series(table[col].to_numpy(dtype=float), index=idx),
               pd.Series(table[sec].to_numpy(dtype=float), index=idx))


def cons(names) -> str:
    """The name of the constant among ``names``: StatsPAI is moving every
    single-equation model to ``Intercept`` (it was ``_cons`` or ``const``)."""
    names = list(getattr(names, "index", names))
    return next(c for c in ("Intercept", "_cons", "const") if c in names)


def f32(x):
    """A variable created by ``generate`` without ``double``: Stata stores it as float."""
    return pd.Series(x).astype(np.float32).astype(float)


def order(model, terms) -> Fit:
    """``model``'s coefficients in Stata's order, for the term-by-term
    comparison. The formula parser puts factor terms (``C(race)``) before the
    continuous ones; Stata keeps the order of the varlist. ``terms`` lists
    the coefficient names in Stata's order (the constant is matched by name
    and may be left out)."""
    params = pd.Series(model.params, dtype=float)
    se = pd.Series(model.std_errors, dtype=float).reindex(params.index)
    missing = [t for t in terms if t not in params.index]
    if missing:
        raise KeyError(missing)
    rest = [t for t in params.index if t not in terms]
    idx = list(terms) + rest
    nobs = getattr(model, "nobs", None)
    return Fit(params[idx], se[idx], None if nobs is None else int(nobs))


def ordered(model, *patterns) -> Fit:
    """``order`` with prefixes: every coefficient whose name starts with the
    first prefix, then the second, ... (``ordered(m, "ttl_exp", "C(race)")``)."""
    names = list(pd.Series(model.params).index)
    terms = []
    for p in patterns:
        hit = [p] if p in names else [n for n in names if n.startswith(p) and n not in terms]
        if not hit:
            raise KeyError(p)
        terms += [n for n in hit if n not in terms]
    return order(model, terms)


def avg_elasticity(model, data, var, kind="eyex", subset=None, eps=1e-5):
    """Stata's ``margins, eyex(var)`` / ``eydx(var)`` / ``dyex(var)`` after a
    linear fit (``sp.margins`` has no elasticities): the sample mean of
    ``dŷ/dx · x/ŷ`` (eyex), ``dŷ/dx / ŷ`` (eydx) or ``dŷ/dx · x`` (dyex), with
    ``dŷ/dx`` a central difference of the prediction (exact for a quadratic) and the delta-method
    standard error from a numerical gradient in the coefficients, as
    ``margins`` computes them. ``subset``: a boolean mask of ``data`` for
    ``over()``. Returns (estimate, standard error)."""
    b0 = model.params.copy()
    V = model.vcov().loc[b0.index, b0.index].to_numpy()
    sample = data.loc[model.sample_index]
    if subset is not None:
        sample = sample[np.asarray(pd.Series(subset, index=data.index).loc[sample.index], bool)]
    h = (1e-4 * (1 + sample[var].abs())).to_numpy()
    up, down = sample.copy(), sample.copy()
    up[var] = up[var] + h
    down[var] = down[var] - h
    x = sample[var].to_numpy()

    def value(b):
        model.params[:] = np.asarray(b)
        try:
            yh = np.asarray(model.predict(sample), float)
            dy = (np.asarray(model.predict(up), float) - np.asarray(model.predict(down), float)) / (2 * h)
        finally:
            model.params[:] = b0.to_numpy()
        return float(np.mean({"eyex": dy * x / yh, "eydx": dy / yh, "dyex": dy * x}[kind]))

    est = value(b0)
    g = np.empty(len(b0))
    for j in range(len(b0)):
        step = eps * max(1.0, abs(b0.iloc[j]))
        bp, bm = b0.copy(), b0.copy()
        bp.iloc[j] += step
        bm.iloc[j] -= step
        g[j] = (value(bp) - value(bm)) / (2 * step)
    return est, float(np.sqrt(g @ V @ g))


_DETAIL = {"N": "N", "mean": "Mean", "sd": "Std. Dev.", "var": "Variance", "skewness": "Skewness",
           "kurtosis": "Kurtosis", "p1": "P1", "p5": "P5", "p10": "P10", "p25": "P25", "p50": "Median",
           "p75": "P75", "p90": "P90", "p95": "P95", "p99": "P99", "sum": "Sum", "min": "Min", "max": "Max"}


def detail(data: pd.DataFrame, var: str, weights=None) -> dict:
    """``summarize var, detail`` through ``sp.sumstats``: a dict keyed like Stata's ``r()``
    (N, mean, sd, var, skewness, kurtosis, p1 ... p99, sum, min, max)."""
    import statspai as sp

    stats = ["n", "mean", "sd", "variance", "skewness", "kurtosis", "p1", "p5", "p10", "p25", "p50",
             "p75", "p90", "p95", "p99", "sum", "min", "max"]
    s = sp.sumstats(data, vars=[var], stats=stats, output="numeric", percentile_method="stata",
                    weights=weights).loc[var]
    return {k: float(s[c]) for k, c in _DETAIL.items()}


def ttest_fit(t) -> Fit:
    """An ``sp.ttest`` result as ``pttest`` writes it: the difference (or the mean
    of a one-sample test), its standard error, t and the degrees of freedom."""
    return scalars(diff=t.estimate, se=t.se, t=t.statistic, df=t.df)


def zap(model, tol: float = 1e-10) -> Fit:
    """``model`` with coefficients smaller than ``tol`` in absolute value set to 0.

    Some first-stage and 3SLS coefficients are exactly zero in theory (an
    interaction of the instrument with one race dummy in the equation of the
    interaction with another); both programs print rounding noise (1e-15) for
    them, which has no relative precision. ``pexz`` in ``stata/`` writes the
    same zeros."""
    b = pd.Series(model.params, dtype=float)
    se = pd.Series(model.std_errors, dtype=float).reindex(b.index)
    b = b.where(b.abs() >= tol, 0.0)
    nobs = getattr(model, "nobs", None)
    return Fit(b, se, None if nobs is None else int(nobs))


_BY = {"N": "count", "mean": "mean", "sd": "std", "Var": "var"}


def by_stats(data: pd.DataFrame, var: str, by, stats=("N", "mean", "sd")) -> Fit:
    """Statistics of ``var`` by one or two grouping variables, as ``pby`` in
    ``stata/`` writes them: terms ``<stat>_<level>[_<level>]``."""
    by = [by] if isinstance(by, str) else list(by)
    g = data.dropna(subset=by).groupby(by)[var].agg([_BY[s] for s in stats])
    out = {}
    for key, row in g.iterrows():
        key = key if isinstance(key, tuple) else (key,)
        lev = "_".join(str(int(k)) for k in key)
        for s in stats:
            out[f"{s}_{lev}"] = row[_BY[s]]
    return scalars(**out)


def only(model, terms) -> Fit:
    """``model``'s coefficients ``terms`` only, in that order (an ordered probit's slopes
    without its cut points, which Stata keeps in separate equations)."""
    params = pd.Series(model.params, dtype=float)
    se = pd.Series(model.std_errors, dtype=float).reindex(params.index)
    terms = list(terms)
    nobs = getattr(model, "nobs", None)
    return Fit(params[terms], se[terms], None if nobs is None else int(nobs))


def km_at(km, times, group=None, prefix="S_") -> dict:
    """Kaplan-Meier survivor function of an ``sp.kaplan_meier`` result at ``times``
    (the last step at or before each time), as ``pkm`` in ``stata/`` writes it."""
    tab = km.survival_table
    if group is not None:
        tab = tab[pd.to_numeric(tab["group"], errors="coerce") == group]
    out = {}
    for t in times:
        s = tab.loc[tab["time"] <= t, "survival"]
        out[f"{prefix}{t}"] = float(s.iloc[-1]) if len(s) else 1.0
    return out


def ic(model) -> Fit:
    """Log likelihood, AIC and BIC as StatsPAI reports them (``model_info`` of a
    likelihood model), to compare with Stata's ``estat ic``."""
    mi = getattr(model, "model_info", {}) or {}
    if "ll" in mi and "aic" in mi:
        return scalars(ll=mi["ll"], aic=mi["aic"], bic=mi["bic"])
    dg = model.diagnostics
    return scalars(ll=dg["Log-Likelihood"], aic=dg["AIC"], bic=dg["BIC"])
