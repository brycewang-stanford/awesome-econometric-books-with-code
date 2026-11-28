"""The Moulton (1986) correction of the authors' ``mmoulton_post.do``.

StatsPAI has no Moulton correction, so the factor is computed here from the
StatsPAI fit, step by step as in Simone Schaner's ``mmoulton`` (Angrist Data
Archive, used for Angrist and Lavy 1999 and MHE Table 6.2.1):

* ``rho_e``: the intraclass correlation of the residuals,
  sum over clusters of sum_{i != k} e_i e_k, divided by s^2 * sum n_g (n_g - 1),
  with s^2 = e'e / (N - K);
* ``rho_x``: the same for each regressor after partialling out the other
  regressors (the first-stage fitted value replaces the endogenous regressor
  in 2SLS), with the variance divided by N - K - 1;
* each variance is multiplied by 1 + (V(n_g)/mean(n_g) + mean(n_g) - 1) *
  rho_e * rho_x (rho_x = 1 for the constant).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
import statspai as sp


@dataclass
class Fit:
    """Coefficients and standard errors in Stata's order (endogenous first, constant last)."""

    params: pd.Series
    std_errors: pd.Series
    nobs: int


def _within_cluster_cross(v: np.ndarray, g: np.ndarray) -> float:
    """sum over clusters of sum_{i != k} v_i v_k."""
    s = pd.Series(v).groupby(g)
    return float((s.sum() ** 2 - s.apply(lambda a: (a**2).sum())).sum())


def mmoulton(data: pd.DataFrame, y: str, x: list[str], cluster: str,
             endog: str | None = None, instrument: str | None = None) -> tuple[Fit, Fit]:
    """Return (conventional, Moulton) fits of the OLS or 2SLS regression."""
    cols = [y, *x, cluster] + ([endog, instrument] if endog else [])
    d = data.dropna(subset=cols)
    if endog is None:
        m = sp.regress(f"{y} ~ {' + '.join(x)}", data=d)
        names = list(x)
        regs = [d[v].to_numpy(float) for v in x]
    else:
        m = sp.iv(f"{y} ~ {' + '.join(x)} + ({endog} ~ {instrument})", data=d, small=True)
        names = [endog, *x]
        # first-stage fitted values (mmoulton: reg endog on all instruments)
        Z = np.column_stack([np.ones(len(d)), *(d[v].to_numpy(float) for v in [*x, instrument])])
        fitted = Z @ np.linalg.lstsq(Z, d[endog].to_numpy(float), rcond=None)[0]
        regs = [fitted] + [d[v].to_numpy(float) for v in x]
    const = next(t for t in m.params.index if t in ("Intercept", "_cons", "const"))
    order = names + [const]
    b = m.params[order]
    se = m.std_errors[order]

    n, k = len(d), len(order)
    X = np.column_stack([d[v].to_numpy(float) for v in names] + [np.ones(n)])
    e = d[y].to_numpy(float) - X @ b.to_numpy()
    g = d[cluster].to_numpy()
    sizes = pd.Series(g).value_counts()
    mbar, varm = sizes.mean(), sizes.var(ddof=1)
    denom = float((sizes * (sizes - 1)).sum())
    rho_e = _within_cluster_cross(e, g) / ((e @ e) / (n - k) * denom)

    factor = np.ones(k)
    for j, xj in enumerate(regs):
        others = [r for i, r in enumerate(regs) if i != j]
        W = np.column_stack([np.ones(n), *others])
        r = xj - W @ np.linalg.lstsq(W, xj, rcond=None)[0]
        rho_x = _within_cluster_cross(r, g) / ((r @ r) / (n - k - 1) * denom)
        factor[j] = 1 + (varm / mbar + mbar - 1) * rho_e * rho_x
    factor[-1] = 1 + (varm / mbar + mbar - 1) * rho_e
    return Fit(b, se, n), Fit(b, se * np.sqrt(factor), n)
