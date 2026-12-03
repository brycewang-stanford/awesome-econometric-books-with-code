"""Put StatsPAI's results in the shape of the Stata export.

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


# --------------------------------------------------------------------------
# Long and Freese's book: helpers for the SPost13 quantities
# --------------------------------------------------------------------------

def strip_ll(model):
    """Log likelihood of a StatsPAI likelihood fit, whatever the key."""
    mi = model.model_info
    for k in ("ll", "log_likelihood", "loglik", "llf"):
        if k in mi and mi[k] is not None:
            return float(mi[k])
    return float(model.diagnostics["Log-Likelihood"])


def lr(res) -> Fit:
    """An ``sp.lrtest(restricted, full)`` result as ``ptest`` writes Stata's
    ``lrtest``: the statistic, its degrees of freedom and the p-value."""
    return tst(res.chi2, res.df, res.p_value)


def fitstat_binary(model, y, xb, link="logit") -> Fit:
    """SPost's ``fitstat, ic`` after ``logit`` / ``probit``, computed from the
    StatsPAI fit: its log likelihoods and its linear prediction ``xb`` on the
    estimation sample, outcome ``y`` (0/1)."""
    from scipy import stats
    y = np.asarray(y, float)
    xb = np.asarray(xb, float)
    n, k = len(y), len(model.params)
    p = 1 / (1 + np.exp(-xb)) if link == "logit" else stats.norm.cdf(xb)
    ll = strip_ll(model)
    ll0 = float(model.model_info["ll_null"])
    lrx2 = 2 * (ll - ll0)
    r2_ml = 1 - np.exp(2 * (ll0 - ll) / n)
    verr = np.pi ** 2 / 3 if link == "logit" else 1.0
    vxb = np.var(xb, ddof=1)
    yhat = (p > 0.5).astype(float)
    correct = np.mean(yhat == y)
    nmax = max(y.sum(), n - y.sum())
    dev = -2 * ll
    return scalars(
        ll=ll, ll_0=ll0, lrx2=lrx2, r2_mf=1 - ll / ll0, r2_mfadj=1 - (ll - k) / ll0,
        r2_ml=r2_ml, r2_cu=r2_ml / (1 - np.exp(2 * ll0 / n)), r2_mz=vxb / (vxb + verr),
        r2_ef=1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2),
        tjur=p[y == 1].mean() - p[y == 0].mean(), r2_ct=correct,
        r2_ctadj=(correct * n - nmax) / (n - nmax), aic=dev + 2 * k, aicbyn=(dev + 2 * k) / n,
        bic=dev + k * np.log(n), bic_dev=dev - (n - k) * np.log(n),
        bic_p=-lrx2 + (k - 1) * np.log(n), Vystar=vxb + verr)


def at_means(model, data, cols, at=None, sample=None, **kw):
    """``margins, at(...) atmeans``: predictions with every regressor in
    ``cols`` at its mean over the estimation sample (factor indicators at
    their shares), the variables in ``at`` at the given values. ``cols`` are
    the model's regressors, entered as numeric columns (indicator variables
    rather than ``C()``), so that a mean can be put in. Returns
    ``sp.margins_at`` on a one-row data set."""
    import statspai as sp
    if sample is not None:
        est = sample
    elif getattr(model, "sample_index", None) is not None:
        est = data.loc[model.sample_index]
    else:   # ologit / mlogit results carry no sample index: complete cases
        est = data.dropna(subset=list(cols))
    row = est[cols].mean().to_frame().T
    at = at or {}
    for k, v in at.items():
        if not isinstance(v, (list, tuple, np.ndarray)):
            row[k] = v
    grid = {k: list(v) for k, v in at.items() if isinstance(v, (list, tuple, np.ndarray))}
    if not grid:
        first = cols[0]
        grid = {first: [float(row[first].iloc[0])]}
    return sp.margins_at(model, row, at=grid, **kw)


def main_eq(model) -> Fit:
    """The regression coefficients of an ordered model without its cut
    points (``pex`` exports the first equation only)."""
    keep = [t for t in model.params.index if not str(t).startswith("/")]
    return Fit(model.params[keep], model.std_errors[keep], getattr(model, "nobs", None))


def cuts(model) -> Fit:
    """The cut points ``/cut1, /cut2, ...`` with their standard errors."""
    keep = [t for t in model.params.index if str(t).startswith("/cut")]
    return Fit(pd.Series(model.params[keep].to_numpy(), index=[k.strip("/") for k in keep]),
               pd.Series(model.std_errors[keep].to_numpy(), index=[k.strip("/") for k in keep]))


# --------------------------------------------------------------------------
# Ordered and generalized ordered models (ch07). StatsPAI's ``margins_at``
# fails after ``ologit`` when the formula has ``I()`` or ``C()`` terms and
# ``sp.predictions`` / ``sp.avg_comparisons`` refuse ologit, so SPost's
# predictions and changes are computed here from the StatsPAI estimates and
# their covariance matrix: Pr(y = j | x) from the fitted parameters, standard
# errors by the delta method with a numerical gradient, as ``margins`` does.

class Ordinal:
    """Pr(y = j | x) of a StatsPAI ``ologit`` / ``oprobit`` (``kind="ordered"``:
    regressors, then the cut points) or ``gologit`` (``kind="gologit"``: one
    block of regressors and a constant per cumulative equation, Pr(y > j) =
    F(x b_j + a_j)) fit. ``cols``: the regressor columns, in the model's
    order; ``prep``: a function that rebuilds derived columns (``agesq``)
    from the others, applied to every frame before predicting."""

    def __init__(self, model, cols, link="logit", kind="ordered", prep=None):
        from scipy import stats
        params = pd.Series(model.params, dtype=float)
        V = model.vcov()
        V = V.loc[params.index, params.index] if hasattr(V, "loc") else pd.DataFrame(V)
        self.theta = params.to_numpy().copy()
        self.V = np.asarray(V, float)
        self.cols, self.kind, self.prep, self.link = list(cols), kind, prep, link
        self.F = (lambda z: 1 / (1 + np.exp(-z))) if link == "logit" else stats.norm.cdf
        k = len(self.cols)
        self.J = len(self.theta) - k + 1 if kind == "ordered" else len(self.theta) // (k + 1) + 1

    def X(self, frame):
        f = self.prep(frame.copy()) if self.prep else frame
        return f[self.cols].to_numpy(float)

    def prob(self, frame, theta=None):
        """n x J matrix of predicted probabilities."""
        t = self.theta if theta is None else theta
        X, k = self.X(frame), len(self.cols)
        if self.kind == "ordered":
            xb = X @ t[:k]
            cum = np.column_stack([self.F(c - xb) for c in t[k:]])            # Pr(y <= j)
            cum = np.column_stack([np.zeros(len(xb)), cum, np.ones(len(xb))])
            return np.diff(cum, axis=1)
        B = t.reshape(self.J - 1, k + 1)
        gt = np.column_stack([self.F(X @ b[:k] + b[k]) for b in B])           # Pr(y > j)
        gt = np.column_stack([np.ones(len(X)), gt, np.zeros(len(X))])
        return -np.diff(gt, axis=1)

    def delta(self, fun, eps=1e-6):
        """``fun(theta)`` -> vector; its value and delta-method standard errors."""
        est = np.atleast_1d(np.asarray(fun(self.theta), float))
        G = np.empty((len(est), len(self.theta)))
        for j, t0 in enumerate(self.theta):
            h = eps * max(1.0, abs(t0))
            up, dn = self.theta.copy(), self.theta.copy()
            up[j] += h
            dn[j] -= h
            G[:, j] = (np.atleast_1d(fun(up)) - np.atleast_1d(fun(dn))) / (2 * h)
        return est, np.sqrt(np.einsum("ij,jk,ik->i", G, self.V, G))

    # SPost quantities -------------------------------------------------------
    def avg(self, frame):
        """theta -> average probabilities over ``frame`` (``margins``)."""
        return lambda t: self.prob(frame, t).mean(axis=0)

    def change(self, frame0, frame1):
        """theta -> average change in the probabilities from frame0 to frame1."""
        return lambda t: self.prob(frame1, t).mean(axis=0) - self.prob(frame0, t).mean(axis=0)

    def marginal(self, frame, var, h=1e-3):
        """theta -> average derivative of the probabilities in ``var``
        (ordered models): dPr(y = j)/dx = [f(c_{j-1} - xb) - f(c_j - xb)] dxb/dx,
        with dxb/dx = (dX/dx) b. dX/dx is a central difference of the design,
        exact for the linear and quadratic terms used here."""
        up, dn = frame.copy(), frame.copy()
        up[var] = up[var].astype("float64") + h   # float32 data would lose h
        dn[var] = dn[var].astype("float64") - h
        dX = (self.X(up) - self.X(dn)) / (2 * h)
        X, k = self.X(frame), len(self.cols)
        f = (lambda z: self.F(z) * (1 - self.F(z))) if self.link == "logit" else \
            (lambda z: np.exp(-z * z / 2) / np.sqrt(2 * np.pi))

        def fun(t):
            xb, dxb = X @ t[:k], dX @ t[:k]
            dens = np.column_stack([np.zeros(len(xb))] + [f(c - xb) for c in t[k:]] + [np.zeros(len(xb))])
            return ((dens[:, :-1] - dens[:, 1:]) * dxb[:, None]).mean(axis=0)
        return fun


def mchange_matrix(results) -> Fit:
    """SPost ``mchange ..., stat(change se)`` r(table) cell by cell: for each
    change a row of estimates then a row of standard errors, columns the
    outcomes; terms r<i>c<j> as ``pmx`` exports them."""
    vals = {}
    i = 0
    for est, se in results:
        for row in (est, se):
            i += 1
            for j, v in enumerate(row, 1):
                vals[f"r{i}c{j}"] = float(v)
    s = pd.Series(vals)
    return Fit(s, pd.Series(0.0, index=s.index))


def by_outcome(est, se) -> Fit:
    """Predictions for several rows (``at()``) and outcomes as -margins- lists
    them after an ordered model: outcome outer, row inner. ``est`` and
    ``se`` are (rows x J) arrays."""
    e, s = np.asarray(est).T.ravel(), np.asarray(se).T.ravel()
    idx = [f"m{j}" for j in range(1, len(e) + 1)]
    return Fit(pd.Series(e, index=idx), pd.Series(s, index=idx))


class Multinomial(Ordinal):
    """Pr(y = j | x) of a StatsPAI ``mlogit`` fit (parameters ``[k]_cons``,
    ``[k]var`` for each non-base outcome k), with the delta-method tools of
    ``Ordinal``. ``outcomes``: all outcome values in order; ``base``: the
    base outcome's value."""

    def __init__(self, model, cols, outcomes, base, prep=None):
        params = pd.Series(model.params, dtype=float)
        V = model.vcov()
        V = V.loc[params.index, params.index] if hasattr(V, "loc") else pd.DataFrame(V)
        self.names = list(params.index)
        self.theta = params.to_numpy().copy()
        self.V = np.asarray(V, float)
        self.cols, self.prep, self.kind, self.link = list(cols), prep, "mlogit", "logit"
        self.outcomes, self.base = list(outcomes), base
        self.J = len(self.outcomes)
        self.pos = {k: [self.names.index(f"[{k}]_cons")] + [self.names.index(f"[{k}]{c}") for c in self.cols]
                    for k in self.outcomes if k != base}

    def prob(self, frame, theta=None):
        t = self.theta if theta is None else theta
        Z = np.column_stack([np.ones(len(frame)), self.X(frame)])
        eta = np.column_stack([np.zeros(len(Z)) if k == self.base else Z @ t[self.pos[k]]
                               for k in self.outcomes])
        eta -= eta.max(axis=1, keepdims=True)
        e = np.exp(eta)
        return e / e.sum(axis=1, keepdims=True)


def eq_fit(model, eqs, terms) -> Fit:
    """Coefficients of a multi-equation StatsPAI fit in Stata's ``e(b)`` order:
    for each equation in ``eqs``, the ``terms`` in order (``_cons`` where
    Stata puts it); names m1, m2, ... as ``pall`` exports them."""
    p, s = pd.Series(model.params, dtype=float), pd.Series(model.std_errors, dtype=float)
    names = [f"[{e}]{t}" if not str(t).startswith("=") else t[1:] for e in eqs for t in terms]
    idx = [f"m{j}" for j in range(1, len(names) + 1)]
    return Fit(pd.Series(p[names].to_numpy(), index=idx), pd.Series(s[names].to_numpy(), index=idx))


class Count(Ordinal):
    """Rates and Pr(y = k | x) of StatsPAI count models, from their estimates,
    with the delta-method tools of ``Ordinal`` (``margins, predict(pr(k))``,
    which StatsPAI's ``margins`` does not offer after count models).

    kind: ``poisson`` / ``nbreg`` (parameters ``_cons``, regressors; for
    ``nbreg`` ln(alpha) is appended with its standard error, the covariance
    with the coefficients taken as zero, as StatsPAI reports it), ``zip`` /
    ``zinb`` (``const``, regressors, ``inflate_*``, ``ln_alpha``) or
    ``hurdle`` (``hurdle_*`` a logit for a positive count, ``count_*`` a
    zero-truncated negative binomial, ``ln_alpha``)."""

    def __init__(self, model, cols, kind, inflate=None):
        p = pd.Series(model.params, dtype=float)
        try:
            V = model.vcov()
            V = pd.DataFrame(V.loc[p.index, p.index] if hasattr(V, "loc") else V, index=p.index, columns=p.index)
        except Exception:   # sp.zip_model / sp.zinb / sp.hurdle store no covariance matrix
            V = pd.DataFrame(np.nan, index=p.index, columns=p.index)
        if kind == "nbreg":
            p["lnalpha"] = np.log(model.model_info["dispersion"])
            V = V.reindex(index=p.index, columns=p.index, fill_value=0.0)
            V.loc["lnalpha", "lnalpha"] = model.model_info["se_lnalpha"] ** 2
        self.names, self.theta, self.V = list(p.index), p.to_numpy().copy(), V.to_numpy(float)
        self.cols, self.kind, self.prep, self.link = list(cols), kind, None, "log"
        icols = list(inflate if inflate is not None else cols)
        ix = lambda names: [self.names.index(n) for n in names]
        if kind in ("poisson", "nbreg"):
            cons = "_cons" if "_cons" in self.names else "Intercept"   # renamed after 1.47
            self.mu_idx = ix([cons] + self.cols)
        elif kind in ("zip", "zinb"):
            self.mu_idx = ix(["const"] + self.cols)
            self.g_idx = ix(["inflate_const"] + [f"inflate_{c}" for c in icols])
        else:
            self.mu_idx = ix(["count_const"] + [f"count_{c}" for c in self.cols])
            self.g_idx = ix(["hurdle_const"] + [f"hurdle_{c}" for c in icols])
        self.icols = icols
        a = {"nbreg": "lnalpha", "zinb": "ln_alpha", "hurdle": "ln_alpha"}.get(kind)
        self.a_idx = self.names.index(a) if a else None

    def _parts(self, frame, t):
        Z = np.column_stack([np.ones(len(frame)), frame[self.cols].to_numpy(float)])
        mu = np.exp(Z @ t[self.mu_idx])
        g = None
        if self.kind in ("zip", "zinb", "hurdle"):
            W = np.column_stack([np.ones(len(frame)), frame[self.icols].to_numpy(float)])
            g = 1 / (1 + np.exp(-(W @ t[self.g_idx])))
        alpha = np.exp(t[self.a_idx]) if self.a_idx is not None else None
        return mu, g, alpha

    @staticmethod
    def _pmf(k, mu, alpha):
        from scipy.special import gammaln
        if alpha is None:
            return np.exp(-mu + k * np.log(mu) - gammaln(k + 1))
        r = 1 / alpha
        return np.exp(gammaln(k + r) - gammaln(k + 1) - gammaln(r)
                      + r * np.log(r / (r + mu)) + k * np.log(mu / (r + mu)))

    def pr(self, frame, k, t=None):
        """Pr(y = k) for every row of ``frame``."""
        t = self.theta if t is None else t
        mu, g, alpha = self._parts(frame, t)
        f = self._pmf(k, mu, alpha)
        if self.kind in ("zip", "zinb"):
            return g * (k == 0) + (1 - g) * f
        if self.kind == "hurdle":
            return 1 - g if k == 0 else g * f / (1 - self._pmf(0, mu, alpha))
        return f

    def rate(self, frame, t=None):
        """The expected count E(y | x)."""
        t = self.theta if t is None else t
        mu, g, alpha = self._parts(frame, t)
        if self.kind in ("zip", "zinb"):
            return (1 - g) * mu
        if self.kind == "hurdle":
            return g * mu / (1 - self._pmf(0, mu, alpha))
        return mu

    def inflate_pr(self, frame, t=None):
        """Pr(always zero) of a zero-inflated model (Stata's ``predict, pr``)."""
        return self._parts(frame, self.theta if t is None else t)[1]
