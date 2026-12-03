"""Panel helpers for Chapters 21-24.

* ``boot_panel``: the resample of whole panels with the shared frequency
  weights of ``mma_sim.py``; a panel drawn k times enters as k panels (new
  identifiers ``id * 1000 + copy``, Stata's ``idcluster()``).
* ``xtpoisson_re``: the Poisson model with gamma random effects of mean 1 and
  variance alpha (Stata's ``xtpoisson, re``), which StatsPAI lacks. Its
  likelihood has a closed form; it is maximized by BFGS with the analytic
  gradient, and the standard errors are the observed-information ones.
"""
import numpy as np
import pandas as pd
from scipy import optimize
from scipy.special import digamma, gammaln
from mmafit import Fit, scalars


def boot_panel(data, weights, id="id"):
    """The resampled panel data: each copy of a panel gets a new id."""
    rep = data.loc[data.index.repeat(np.asarray(weights, dtype=int))].copy()
    copy = rep.groupby(level=0).cumcount() + 1
    rep[id] = rep[id] * 1000 + copy.to_numpy()
    return rep.reset_index(drop=True)


class XtPoissonRE:
    def __init__(self, names, theta, V, ll, n):
        self.theta, self.V, self.ll = theta, V, ll
        k = len(names)
        se = np.sqrt(np.diag(V))
        self.fit = Fit(pd.Series(theta[:k], index=names), pd.Series(se[:k], index=names), n)
        self.aux = scalars(ln_alpha=theta[k], se_ln_alpha=se[k], ll=ll)


def xtpoisson_re(data, y, x, group, start=None):
    """Gamma random-effects Poisson; parameters (x..., _cons, ln alpha)."""
    X = np.column_stack([data[x].to_numpy(float), np.ones(len(data))])
    yv = data[y].to_numpy(float)
    _, g = np.unique(data[group].to_numpy(), return_inverse=True)
    Y = np.bincount(g, weights=yv)
    const = -gammaln(yv + 1).sum()
    k = X.shape[1]

    def negll(th):
        eta = X @ th[:k]
        mu = np.exp(eta)
        a = np.exp(-th[k])
        M = np.bincount(g, weights=mu)
        return -((yv * eta).sum() + const + np.sum(gammaln(a + Y) - gammaln(a) + a * np.log(a)
                                                    - (a + Y) * np.log(a + M)))

    def grad(th):
        mu = np.exp(X @ th[:k])
        a = np.exp(-th[k])
        M = np.bincount(g, weights=mu)
        r = ((a + Y) / (a + M))[g]
        gb = X.T @ (yv - r * mu)
        dla = digamma(a + Y) - digamma(a) + np.log(a) + 1 - np.log(a + M) - (a + Y) / (a + M)
        return -np.append(gb, -a * dla.sum())

    if start is None:
        start = np.zeros(k + 1)
        start[k - 1] = np.log(yv.mean())
    opt = optimize.minimize(negll, start, jac=grad, method="BFGS", options={"gtol": 1e-9, "maxiter": 5000})
    th = opt.x
    H = np.zeros((k + 1, k + 1))
    for j in range(k + 1):
        e = np.zeros(k + 1)
        e[j] = 1e-6 * max(1, abs(th[j]))
        H[:, j] = (grad(th + e) - grad(th - e)) / (2 * e[j])
    V = np.linalg.inv((H + H.T) / 2)
    return XtPoissonRE(list(x) + ["_cons"], th, V, -opt.fun, len(data))
