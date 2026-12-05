"""Helpers for the ISLP labs that StatsPAI 1.47.0 does not provide.

``tools/compare.py`` compares an example term by term when it has
``params`` and ``std_errors``; ``scalars`` and ``vector`` put plain numbers
in that shape (the Stata side writes them with ``pnum``).

The rest are small NumPy/SciPy versions of what the labs take from the
ISLP package and older scikit-learn, each listed in
``StatsPAI-problems/StatsPAI问题汇总-islp-statistical-learning-done.md``:

* ``OrthoPoly``: the orthogonal polynomials of ``ISLP.models.poly`` (the
  construction of R's ``poly()``: Q·diag(R) of the centred Vandermonde
  matrix, columns scaled to unit length, a three-term recurrence for new
  data);
* ``lda`` / ``qda``: discriminant analysis with the covariance estimates of
  the book (pooled divisor n - K, class divisor n_k - 1), which scikit-learn
  used when the book was written; scikit-learn 1.9 divides by n and n_k.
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


# --------------------------------------------------------------------------
# Orthogonal polynomials and splines


class OrthoPoly:
    """``poly(x, degree)`` of ISLP / R: fit on one sample, apply to another."""

    def __init__(self, degree: int):
        self.degree = degree

    def fit(self, x):
        x = np.asarray(x, float)
        xbar = x.mean()
        xc = x - xbar
        V = np.power.outer(xc, np.arange(self.degree + 1))
        Q, R = np.linalg.qr(V)
        Z = Q * np.diag(R)
        norm2 = (Z ** 2).sum(0)
        self.alpha = ((xc[:, None] * Z ** 2).sum(0) / norm2 + xbar)[: self.degree]
        self.norm2 = np.r_[1.0, norm2]
        return self

    def transform(self, x):
        x = np.asarray(x, float)
        n, d = len(x), self.degree
        Z = np.ones((n, d + 1))
        Z[:, 1] = x - self.alpha[0]
        for i in range(1, d):
            Z[:, i + 1] = (x - self.alpha[i]) * Z[:, i] - (self.norm2[i + 1] / self.norm2[i]) * Z[:, i - 1]
        Z = Z / np.sqrt(self.norm2[1:])
        return Z[:, 1:]

    def frame(self, x, name: str):
        return pd.DataFrame(self.transform(x), columns=[f"{name}{j + 1}" for j in range(self.degree)])


def quantile7(x, q):
    """np.percentile's default (linear, R type 7) quantiles, used for spline knots."""
    return np.percentile(np.asarray(x, float), np.asarray(q, float) * 100)


def _mvn_logpdf(X, mu, S):
    L = np.linalg.cholesky(S)
    z = np.linalg.solve(L, (X - mu).T)
    return -0.5 * (z ** 2).sum(0) - np.log(np.diag(L)).sum() - 0.5 * X.shape[1] * np.log(2 * np.pi)


def _posterior(logp):
    logp = logp - logp.max(1, keepdims=True)
    p = np.exp(logp)
    return p / p.sum(1, keepdims=True)


def lda(X, y, Xnew):
    """LDA with priors equal to the class shares and the pooled within-class
    covariance (divisor n - K): posterior probabilities of ``Xnew`` and, for
    two classes, the canonical coefficients (``scalings_``: S^-1 (mu_1 - mu_0)
    scaled to unit within-class variance)."""
    X, y, Xnew = np.asarray(X, float), np.asarray(y), np.asarray(Xnew, float)
    classes = np.unique(y)
    pri = np.array([(y == c).mean() for c in classes])
    mus = np.array([X[y == c].mean(0) for c in classes])
    W = sum((X[y == c] - mus[j]).T @ (X[y == c] - mus[j]) for j, c in enumerate(classes))
    S = W / (len(y) - len(classes))
    logp = np.column_stack([_mvn_logpdf(Xnew, mus[j], S) + np.log(pri[j]) for j in range(len(classes))])
    a = np.linalg.solve(S, mus[1] - mus[0])
    return classes, _posterior(logp), mus, pri, a / np.sqrt(a @ S @ a)


def qda(X, y, Xnew):
    """Posterior probabilities of QDA (class covariances with divisor n_k - 1)."""
    X, y, Xnew = np.asarray(X, float), np.asarray(y), np.asarray(Xnew, float)
    classes = np.unique(y)
    pri = np.array([(y == c).mean() for c in classes])
    covs = [np.cov(X[y == c], rowvar=False) for c in classes]
    logp = np.column_stack([_mvn_logpdf(Xnew, X[y == c].mean(0), covs[j]) + np.log(pri[j])
                            for j, c in enumerate(classes)])
    return classes, _posterior(logp), covs
