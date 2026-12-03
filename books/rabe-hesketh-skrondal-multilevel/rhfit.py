"""Put StatsPAI's results in the shape of the Stata export (after the
helpers of the Mitchell book in this repository).

``tools/compare.py`` compares an example term by term when it has
``params`` and ``std_errors``. The helpers below wrap the results that are
not models, in the order the book-local Stata helpers in ``stata/`` write
them (terms ``m1, m2, ...`` follow the row order of Stata's table):

* ``mg``: an ``sp.margins`` / ``sp.margins_at`` / ``sp.contrast`` table (``pmg``);
* ``slopes``: ``sp.margins(..., variables=[x])`` at several points
  (``margins, dydx(x) at(...)``, exported by ``pmg``);
* ``points``: ``sp.margins_at`` at points that are not a grid
  (``margins, at(...) at(...)``, ``pmg``);
* ``lcs``: several ``sp.lincom`` results (a ``contrast`` table, ``pmg``);
* ``pw``: an ``sp.pwcompare`` table (``pvs``);
* ``lc``: one ``sp.lincom`` / ``sp.nlcom`` result, term ``est`` (``plc``);
* ``tst`` / ``test_dict``: a test, terms ``stat, df, p`` (``ptest``);
* ``scalars``: several named numbers (``pnum``).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd
import statspai as sp


@dataclass
class Fit:
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None


def _terms(b, se) -> Fit:
    idx = [f"m{j}" for j in range(1, len(b) + 1)]
    return Fit(pd.Series(np.asarray(b, float), index=idx), pd.Series(np.asarray(se, float), index=idx))


def scalars(**values) -> Fit:
    """Several numbers as one example: term name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def tst(stat, df, p) -> Fit:
    """A test statistic with its (numerator) degrees of freedom and p-value."""
    return scalars(stat=stat, df=df, p=p)


def test_dict(res: dict) -> Fit:
    """An ``sp.test`` dictionary as ``ptest`` writes it."""
    df = res.get("df", res.get("df_num", res.get("df1")))
    if isinstance(df, (tuple, list)):
        df = df[0]
    return tst(res["statistic"], df, res.get("pvalue", res.get("p_value")))


def lc(res) -> Fit:
    return Fit(pd.Series({"est": res["estimate"]}), pd.Series({"est": res["se"]}))


def mg(table: pd.DataFrame, col: Optional[str] = None) -> Fit:
    if col is None:
        col = next(c for c in ("margin", "dy/dx", "dydx", "contrast", "diff", "estimate", "effect")
                   if c in table.columns)
    sec = next(c for c in ("se", "std_err", "std_error") if c in table.columns)
    return _terms(table[col].to_numpy(float), table[sec].to_numpy(float))


def slopes(result, data, var: str, grid: list[dict]) -> pd.DataFrame:
    """``margins, dydx(var) at(...)``: one ``sp.margins`` call per point of
    ``grid`` (``sp.margins`` takes one value per ``at`` variable)."""
    rows = []
    for at in grid:
        t = sp.margins(result, data=data, variables=[var], at=at)
        rows.append(t.iloc[[0]].assign(**{k: v for k, v in at.items()}))
    return pd.concat(rows, ignore_index=True)


def points(result, data, pts: list[dict], **kw) -> pd.DataFrame:
    """``margins, at(a=1 b=2) at(a=3 b=4)``: predictive margins at points that
    are not a Cartesian grid, one ``sp.margins_at`` call per point."""
    rows = [sp.margins_at(result, data=data, at={k: [v] for k, v in p.items()}, **kw) for p in pts]
    return pd.concat(rows, ignore_index=True)


def lcs(result, exprs: list[str]) -> Fit:
    """Several linear combinations (the rows of a ``contrast`` table)."""
    res = [sp.lincom(result, e) for e in exprs]
    return _terms([r["estimate"] for r in res], [r["se"] for r in res])


def pw(table: pd.DataFrame) -> Fit:
    return _terms(table["diff"].to_numpy(float), table["se"].to_numpy(float))


def grid(**axes) -> list[dict]:
    """The points of ``at(a=(...) b=(...))`` in Stata's order (last varies fastest)."""
    keys = list(axes)
    out = [{}]
    for k in keys:
        out = [dict(p, **{k: v}) for p in out for v in axes[k]]
    return out


CONST = ("_cons", "const", "Intercept", "(Intercept)")


def _se(model) -> pd.Series:
    se = getattr(model, "std_errors", None)
    if se is None:
        se = getattr(model, "bse")
    return pd.Series(se, dtype=float)


def _n(model):
    for a in ("nobs", "n_obs"):
        v = getattr(model, a, None)
        if v is not None:
            return int(v)
    return None


def fx(model, terms, const: bool = True) -> Fit:
    """The coefficients ``terms`` (and the constant) of any StatsPAI fit, in
    Stata's order; auxiliary parameters (variance components, cut points,
    dispersion) are left out. Works with ``std_errors`` or ``bse``."""
    params = pd.Series(model.params, dtype=float)
    se = _se(model).reindex(params.index)
    missing = [t for t in terms if t not in params.index]
    if missing:
        raise KeyError(missing)
    idx = list(terms)
    c = next((t for t in params.index if t in CONST), None)
    if const and c is not None:
        idx.append(c)
    return Fit(params[idx], se[idx], _n(model))


def hs(res: dict) -> Fit:
    """An ``sp.hausman`` result as ``ptest`` writes it (chi2, df, p)."""
    return tst(res["chi2"] if "chi2" in res else res["statistic"], res["df"],
               res.get("p_value", res.get("pvalue")))


def order(model, terms) -> Fit:
    """``model``'s coefficients in Stata's order for the term-by-term
    comparison (the formula parser puts ``C()`` terms first; Stata keeps
    the order of the varlist). The constant is matched by name."""
    params = pd.Series(model.params, dtype=float)
    se = pd.Series(model.std_errors, dtype=float).reindex(params.index)
    missing = [t for t in terms if t not in params.index]
    if missing:
        raise KeyError(missing)
    rest = [t for t in params.index if t not in terms]
    idx = list(terms) + rest
    nobs = getattr(model, "nobs", None)
    return Fit(params[idx], se[idx], None if nobs is None else int(nobs))


def f32(x):
    """A variable created by ``generate`` without ``double``: Stata stores it as float."""
    if np.ndim(x) == 0:
        return float(np.float32(x))
    return pd.Series(x).astype(np.float32).astype(float)


def lcw(result, var: str, rows: list, levels: list, base=None, name=None) -> Fit:
    """Contrasts of a factor's levels with weights (``contrast {var w1 w2 ...}``
    or an operator such as ``g.``/``h.``/``p.``): each row of weights over
    ``levels`` becomes an ``sp.lincom`` of the treatment-coded coefficients
    ``C(var)[T.level]``; the base level's coefficient is zero. In a model in
    which ``var`` does not interact, these are Stata's asbalanced contrasts."""
    base = levels[0] if base is None else base
    name = name or f"C({var})"
    exprs = []
    for w in rows:
        parts = [f"{float(c)!r}*{name}[T.{lev}]" for c, lev in zip(w, levels) if lev != base and c != 0]
        exprs.append(" + ".join(parts) if parts else "0")
    return lcs(result, exprs)


def vc(result) -> Fit:
    """The variance components of an ``sp.mixed`` fit in the order ``pvc``
    writes them: var(slope), var(_cons), cov, var(Residual) with a random
    slope; var(_cons), var(Residual) without."""
    v, s = result.variance_components, result.variance_components_se
    slope = [k for k in v if k.startswith("var(") and k not in ("var(_cons)", "var(Residual)")]
    if slope:
        x = slope[0][4:-1]
        cov = next(k for k in v if k.startswith("cov(") and x in k)
        keys = [f"var({x})", "var(_cons)", cov, "var(Residual)"]
    else:
        keys = ["var(_cons)", "var(Residual)"]
    return _terms([v[k] for k in keys], [s[k] for k in keys])


def wald(result, names) -> Fit:
    """``testparm`` after ``mixed``: ``MixedResult.wald_test`` (chi-squared)."""
    r = result.wald_test(list(names))
    return tst(r["chi2"], r["df"], r["p_value"])


def mevar(result) -> Fit:
    """The random-effect variances of an ``sp.melogit`` / ``sp.mepoisson`` /
    ``sp.meologit`` fit with their standard errors, in the order of
    ``result.variance_components`` (Stata: ``nlcom (_b[/var(...)])``)."""
    v = result.variance_components
    s = getattr(result, "variance_components_se", None) or {}
    keys = [k for k in v if k.startswith("var(")]
    return _terms([v[k] for k in keys], [s.get(k, np.nan) for k in keys])
