"""Put results that are not fitted models in the shape of the Stata export.

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``:

* ``scalars(name=value, ...)``: several numbers as one example (Stata ``pnum``);
* ``vector(prefix, values)``: a vector of numbers, terms ``prefix1, prefix2, ...``;
* ``coef(fit, term)``: one coefficient with its standard error, term ``est``.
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


def scalars(**values) -> Fit:
    """Several numbers as one example: term name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def vector(prefix: str, values) -> Fit:
    """A vector of numbers as terms ``prefix1, prefix2, ...``."""
    v = np.asarray(values, dtype=float).ravel()
    return scalars(**{f"{prefix}{j + 1}": x for j, x in enumerate(v)})


def coef(fit, term: str) -> Fit:
    """One coefficient of a fit and its standard error, as term ``est``."""
    return Fit(pd.Series({"est": float(fit.params[term])}),
               pd.Series({"est": float(fit.std_errors[term])}))


def logit_ps(X: np.ndarray, z: np.ndarray, tol: float = 1e-12, maxit: int = 100) -> np.ndarray:
    """Fitted probabilities of a logit of z on X (X holds the constant), by Newton's
    method: the inner loop of the bootstrap, where refitting ``sp.logit`` thousands
    of times would be slow. The point estimates use ``sp.logit`` itself."""
    b = np.zeros(X.shape[1])
    for _ in range(maxit):
        p = 1 / (1 + np.exp(-X @ b))
        step = np.linalg.solve((X * (p * (1 - p))[:, None]).T @ X, X.T @ (z - p))
        b += step
        if np.max(np.abs(step)) < tol:
            break
    return 1 / (1 + np.exp(-X @ b))


def ols_fitted(y: np.ndarray, X: np.ndarray, rows: np.ndarray) -> np.ndarray:
    """Fitted values for all units of an OLS of y on X fitted on ``rows`` only."""
    b = np.linalg.lstsq(X[rows], y[rows], rcond=None)[0]
    return X @ b


def lm_coef(A: np.ndarray, v: np.ndarray, tol: float = 1e-7) -> np.ndarray:
    """OLS coefficients as R's lm(): a column that is (nearly) a linear combination
    of the columns before it is aliased and gets NaN, the others are fitted."""
    keep, Q = [], np.zeros((A.shape[0], 0))
    for j in range(A.shape[1]):
        a = A[:, j] - Q @ (Q.T @ A[:, j])
        if np.linalg.norm(a) > tol * max(np.linalg.norm(A[:, j]), 1e-300):
            keep.append(j)
            Q = np.column_stack([Q, a / np.linalg.norm(a)])
    b = np.full(A.shape[1], np.nan)
    b[keep] = np.linalg.lstsq(A[:, keep], v, rcond=None)[0]
    return b


def logit_coef(X: np.ndarray, z: np.ndarray, maxit: int = 25) -> np.ndarray:
    """Logit coefficients by Newton's method from b = 0, stopped by glm()'s rule
    (relative change of the deviance below 1e-8, at most 25 steps). A column
    aliased with the ones before it gets coefficient 0 (R's glm() reports NA
    and predicts without it). Under (quasi-)separation, where the maximum
    likelihood estimate does not exist, the result is that of the last step."""
    keep = ~np.isnan(lm_coef(X, z.astype(float)))
    b = np.zeros(X.shape[1])
    Xk = X[:, keep]
    bk = np.zeros(Xk.shape[1])
    dev_old = np.inf
    for _ in range(maxit):
        p = 1 / (1 + np.exp(-Xk @ bk))
        bk = bk + np.linalg.lstsq((Xk * (p * (1 - p))[:, None]).T @ Xk, Xk.T @ (z - p), rcond=None)[0]
        p = np.clip(1 / (1 + np.exp(-Xk @ bk)), 1e-300, 1 - 1e-16)
        dev = -2 * np.sum(z * np.log(p) + (1 - z) * np.log1p(-p))
        if abs(dev - dev_old) / (abs(dev) + 0.1) < 1e-8:
            break
        dev_old = dev
    b[keep] = bk
    return b
