"""The parts of ``ivreg2`` that StatsPAI does not have, written out in NumPy.

``sp.iv`` / ``sp.ivreg`` give 2SLS, LIML and two-step GMM with classical,
heteroskedasticity-robust and clustered variances, the Sargan and Hansen J
tests and the weak-identification statistics. Chapter 8 also uses

* a HAC (Bartlett kernel) weight matrix and variance, ``ivreg2, bw(#)``;
* the Hansen J statistic after robust 2SLS;
* the C (difference-in-Sargan/Hansen) statistic, ``orthog()`` and ``endog()``;
* the Pagan-Hall heteroskedasticity tests of ``ivhettest``.

The functions follow the formulas of Baum, Schaffer and Stillman (2003,
2007) as ``ivreg2`` 4.1 implements them: no small-sample corrections, the
moment covariance ``S = (1/N) sum_j k(j/bw) sum_t u_t u_{t-j} z_t z_{t-j}'``
with Bartlett weights ``k = 1 - j/bw``, and in the C statistic the
restricted model's ``S`` is the submatrix of the unrestricted one.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import stats


@dataclass
class GMM:
    params: pd.Series
    std_errors: pd.Series
    nobs: int
    j: float
    jdf: int
    S: np.ndarray
    resid: np.ndarray


def design(data: pd.DataFrame, y: str, exog: list, endog: list, excluded: list):
    """y, X = [endog, exog, const] and Z = [excluded, exog, const] on the
    complete rows (ivreg2's column order: endogenous first)."""
    d = data.dropna(subset=[y] + exog + endog + excluded)
    one = np.ones((len(d), 1))
    X = np.hstack([d[endog].to_numpy(float), d[exog].to_numpy(float), one])
    Z = np.hstack([d[excluded].to_numpy(float), d[exog].to_numpy(float), one])
    return d[y].to_numpy(float), X, Z, endog + exog + ["_cons"], d.index


def omega(u, Z, robust=True, bw=None):
    """(1/N) times the long-run covariance of z_t u_t (ivreg2's S)."""
    n = len(u)
    if not robust and bw is None:
        return (u @ u / n) * (Z.T @ Z) / n
    zu = Z * u[:, None]
    S = zu.T @ zu / n
    if bw:
        for j in range(1, int(bw)):
            w = 1 - j / bw
            G = zu[j:].T @ zu[:-j] / n
            S = S + w * (G + G.T)
    return S


def fit(y, X, Z, names, *, robust=True, bw=None, gmm2s=False, W=None):
    """2SLS (``gmm2s=False``) or two-step efficient GMM, as ``ivreg2``."""
    n = len(y)
    QXZ, QZZ, QZy = X.T @ Z / n, Z.T @ Z / n, Z.T @ y / n
    W1 = np.linalg.inv(QZZ) if W is None else W
    A = np.linalg.inv(QXZ @ W1 @ QXZ.T)
    b = A @ QXZ @ W1 @ QZy
    u = y - X @ b
    S = omega(u, Z, robust, bw)
    if gmm2s:
        W2 = np.linalg.inv(S)
        A2 = np.linalg.inv(QXZ @ W2 @ QXZ.T)
        b = A2 @ QXZ @ W2 @ QZy
        u = y - X @ b
        V = A2 / n
        # J at the efficient estimates, with the first-step S (ivreg2)
        Wj = W2
        gbar = Z.T @ u / n
    else:
        V = A @ QXZ @ W1 @ S @ W1 @ QXZ.T @ A / n if (robust or bw) else (u @ u / n) * A / n
        # J: the minimised objective of efficient GMM with this S (ivreg2)
        Wj = np.linalg.inv(S)
        be = np.linalg.solve(QXZ @ Wj @ QXZ.T, QXZ @ Wj @ QZy)
        gbar = Z.T @ (y - X @ be) / n
    j = float(n * gbar @ Wj @ gbar)
    return GMM(pd.Series(b, index=names), pd.Series(np.sqrt(np.diag(V)), index=names), n, j,
               Z.shape[1] - X.shape[1], S, u)


def cstat(y, X, Z, names, keep, *, robust=True, bw=None, gmm2s=True):
    """``orthog()``: J of the full model minus J of the model whose
    instruments are the columns ``keep`` of Z, with the matching submatrix
    of the full model's S."""
    full = fit(y, X, Z, names, robust=robust, bw=bw, gmm2s=gmm2s)
    Zr = Z[:, keep]
    Sr = full.S[np.ix_(keep, keep)]
    n = len(y)
    QXZ, QZy = X.T @ Zr / n, Zr.T @ y / n
    W = np.linalg.inv(Sr)
    b = np.linalg.solve(QXZ @ W @ QXZ.T, QXZ @ W @ QZy)
    u = y - X @ b
    g = Zr.T @ u / n
    jr = float(n * g @ W @ g)
    return full.j - jr, full.j


def pagan_hall(u, X, Xhat, psi):
    """ivhettest's Pagan-Hall general and normal-errors statistics, the
    White/Koenker nR2 and the Breusch-Pagan/Godfrey/Cook-Weisberg statistic.
    ``X``: the regressors and ``Xhat`` their first-stage fits (both with the
    constant); ``psi``: the indicator variables."""
    n = len(u)
    Xu = X * u[:, None]
    sigma2 = np.mean(u ** 2)
    mu3, mu4 = np.mean(u ** 3), np.mean(u ** 4)
    psi = psi - psi.mean(axis=0)
    D = psi.T @ (u ** 2 - sigma2) / n
    PP = psi.T @ psi
    XhXh_inv = np.linalg.inv(Xhat.T @ Xhat)
    G = psi.T @ Xu / n
    B4 = 4 * sigma2 * G @ (n * XhXh_inv) @ G.T
    B2 = -2 * mu3 * (psi.T @ Xhat / n) @ (n * XhXh_inv) @ G.T

    def H(B):
        return float(n * D @ np.linalg.pinv(B) @ D)

    return {
        "ph": H((mu4 - sigma2 ** 2) / n * PP + B2 + B2.T + B4),
        "phnorm": H(2 * sigma2 ** 2 / n * PP + B4),
        "nr2": H((mu4 - sigma2 ** 2) / n * PP),
        "bpg": H(2 * sigma2 ** 2 / n * PP),
        "df": psi.shape[1],
    }


def chi2_p(stat, df):
    return float(stats.chi2.sf(stat, df))
