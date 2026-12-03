"""Duration-model helpers for Chapters 17-19.

* ``sts_columns``: Stata's ``sts gen`` columns (Kaplan-Meier survivor with
  log-log bounds, Nelson-Aalen cumulative hazard and its s.e., d/n) from
  ``sp.survival.kaplan_meier``.
* ``hazard_form``: the proportional-hazard coefficients of ``streg, nohr``
  from an ``sp.survreg`` (accelerated failure time) fit.
* ``ph_ml``: exponential or Weibull proportional hazards, optionally with
  inverse-Gaussian frailty, by maximum likelihood (``streg ...,
  frailty(invgauss)``), with Stata's robust sandwich. StatsPAI's
  ``survreg`` has gamma frailty only.
"""
import numpy as np
import pandas as pd
import statspai as sp
from scipy import optimize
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
        tab["na"] = dn.cumsum()
        tab["na_se"] = np.sqrt((tab.n_event / tab.n_risk ** 2).cumsum())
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


class PHFit:
    """Result of ``ph_ml``: coefficients, ln p, ln theta, robust covariance."""

    def __init__(self, names, theta, V, ll, n, weibull, frailty):
        self.names, self.theta, self.V, self.ll, self.n = names, theta, V, ll, n
        self.weibull, self.frailty = weibull, frailty
        k = len(names)
        self.fit = Fit(pd.Series(theta[:k], index=names), pd.Series(np.sqrt(np.diag(V))[:k], index=names), n)

    def aux(self):
        k, se = len(self.names), np.sqrt(np.diag(self.V))
        out, j = {}, k
        if self.weibull:
            out.update(ln_p=self.theta[j], se_ln_p=se[j])
            j += 1
        if self.frailty:
            out.update(ln_the=self.theta[j], se_ln_the=se[j])
        return scalars(**out)


def ph_ml(t, d, X, names, weibull=True, frailty=None, start=None):
    """Weibull (or exponential) PH model, hazard exp(x'b) p t^(p-1), with
    inverse-Gaussian frailty (frailty='invgauss') of mean 1 and variance
    theta: S(t) = exp{(1 - sqrt(1 + 2 theta H0))/theta}. Parameters (b, ln p,
    ln theta); BFGS from ``start``, then Newton-Raphson with the analytic
    score and a numerical Hessian; the robust sandwich carries N/(N-1). The log likelihood is that
    of log t, as streg reports it."""
    t, d, X = np.asarray(t, float), np.asarray(d, float), np.asarray(X, float)
    n, k = X.shape
    logt = np.log(t)
    ig = frailty == "invgauss"

    def unpack(th):
        b = th[:k]
        j = k
        lnp = th[j] if weibull else 0.0
        j += weibull
        lnth = th[j] if ig else None
        return b, lnp, lnth

    def ll_obs(th):
        b, lnp, lnth = unpack(th)
        p = np.exp(lnp)
        xb = X @ b
        u = np.exp(xb + p * logt)                       # H0(t)
        lh0 = xb + lnp + (p - 1) * logt
        if not ig:
            return d * lh0 - u
        tht = np.exp(lnth)
        A = 1 + 2 * tht * u
        return d * (lh0 - 0.5 * np.log(A)) + (1 - np.sqrt(A)) / tht

    def scores(th):
        b, lnp, lnth = unpack(th)
        p = np.exp(lnp)
        xb = X @ b
        u = np.exp(xb + p * logt)
        if ig:
            tht = np.exp(lnth)
            A = 1 + 2 * tht * u
            dldu = -d * tht / A - 1 / np.sqrt(A)
        else:
            dldu = -np.ones(n)
        cols = [X * (d + dldu * u)[:, None]]
        if weibull:
            cols.append((d * (1 + p * logt) + dldu * u * p * logt)[:, None])
        if ig:
            dth = -d * u / A - (1 - np.sqrt(A)) / tht ** 2 - u / (tht * np.sqrt(A))
            cols.append((dth * tht)[:, None])
        return np.hstack(cols)

    def hessian(th, h=1e-6):
        m = len(th)
        H = np.zeros((m, m))
        for j in range(m):
            e = np.zeros(m)
            e[j] = h * max(1.0, abs(th[j]))
            H[:, j] = (scores(th + e).sum(0) - scores(th - e).sum(0)) / (2 * e[j])
        return (H + H.T) / 2

    m = k + weibull + ig
    th = np.zeros(m) if start is None else np.asarray(start, float).copy()
    if start is None:
        th[k - 1] = np.log(d.sum() / t.sum())          # the constant is last in X
    with np.errstate(over="ignore", invalid="ignore"):
        opt = optimize.minimize(lambda x: -np.nan_to_num(ll_obs(x).sum(), nan=-1e300),
                                th, jac=lambda x: -scores(x).sum(0), method="BFGS",
                                options={"gtol": 1e-8, "maxiter": 5000})
    th = opt.x
    for _ in range(50):                                  # Newton polish
        g = scores(th).sum(0)
        step = np.linalg.solve(-hessian(th), g)
        f0, lam = ll_obs(th).sum(), 1.0
        while ll_obs(th + lam * step).sum() < f0 and lam > 1e-10:
            lam /= 2
        th = th + lam * step
        if abs(g @ step) < 1e-12:
            break
    Hinv = np.linalg.inv(-hessian(th))
    S = scores(th)
    V = n / (n - 1) * Hinv @ (S.T @ S) @ Hinv
    ll = ll_obs(th).sum() + np.sum(d * logt)
    return PHFit(list(names), th, V, ll, n, weibull, ig)
