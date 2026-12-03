"""``margins, vce(unconditional)``: average marginal effects whose standard
errors also allow for the sampling variation of the covariates.

``sp.margins`` gives the delta-method standard errors (Stata's default
``vce(delta)``), which treat the covariates as fixed. With
``vce(unconditional)`` Stata linearises the average effect
``m(b) = (1/N) Σ g_i(b)`` jointly in the data and in the estimates:

    c_i = (g_i(b) − m) / N + G A s_i,     V = N/(N−1) Σ c_i c_i',

with ``s_i`` the score of observation ``i``, ``A`` the inverse of the
negative Hessian of the log likelihood and ``G = ∂m/∂b``. After a fit with
``vce(robust)`` this is the variance Stata reports. The scores and the
Hessian are taken numerically from a per-observation log likelihood, so
the same function serves any model whose likelihood can be written down.
"""

from __future__ import annotations

import numpy as np


def _jac(f, b, eps=1e-6):
    """Central-difference Jacobian of a vector-valued ``f`` at ``b``:
    shape ``f(b).shape + (len(b),)``."""
    b = np.asarray(b, float)
    cols = []
    for j in range(len(b)):
        h = eps * max(1.0, abs(b[j]))
        up, dn = b.copy(), b.copy()
        up[j] += h
        dn[j] -= h
        cols.append((np.asarray(f(up)) - np.asarray(f(dn))) / (2 * h))
    return np.stack(cols, axis=-1)


def unconditional(b, loglik_i, g_i):
    """Average effects ``m = mean_i g_i(b)`` and their unconditional standard
    errors. ``loglik_i(b)``: the (N,) log likelihood contributions;
    ``g_i(b)``: the (N, M) per-observation effects. Returns (m, se)."""
    b = np.asarray(b, float)
    S = _jac(loglik_i, b)                                  # N x K scores
    H = _jac(lambda c: _jac(loglik_i, c).sum(axis=0), b, eps=1e-5)
    A = np.linalg.inv(-(H + H.T) / 2)
    g = np.asarray(g_i(b), float)
    n = len(g)
    m = g.mean(axis=0)
    G = _jac(lambda c: np.asarray(g_i(c), float).mean(axis=0), b)   # M x K
    C = (g - m) / n + S @ A @ G.T
    V = n / (n - 1) * C.T @ C
    return m, np.sqrt(np.diag(V))
