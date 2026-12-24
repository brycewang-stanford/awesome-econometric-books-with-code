"""Shared helpers of the chapter scripts.

* ``Fit`` / ``scalars``: put numbers in the shape ``tools/compare.py`` reads
  (the do-files write the same names with ``pnum``).
* ``RLasso``: StatsPAI's rigorous lasso (``sp.rlasso``) as a scikit-learn
  estimator, so that it can be a learner of ``sp.dml``.
  ``iteration="hdm"`` is R's ``hdm::rlasso`` (what the book's ``hdmpy``
  runs); ``iteration="lassopack"`` is Stata's ``rlasso`` (lassopack), the
  reference run. The two differ only in how the penalty loadings are
  iterated (see each chapter).
* ``Logit``: an unpenalised logit as a scikit-learn classifier (scikit-learn's
  default ``LogisticRegression`` has an L2 penalty, Stata's ``logit`` none).
* ``crossfit``: out-of-fold predictions on given fold labels.
* ``kfold_ids``: the fold label of every row under scikit-learn's
  ``KFold(n_splits, shuffle=True, random_state=seed)``, the splitter of the
  book's ``dml`` functions; the labels are saved for the do-files.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd
import statspai as sp
from sklearn.base import BaseEstimator, ClassifierMixin, RegressorMixin, clone
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import KFold


@dataclass
class Fit:
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None


def scalars(**values) -> Fit:
    """Several numbers as one example: term name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def est(b, se, **more) -> Fit:
    """An estimate and its standard error (term ``b``), plus named extras."""
    p = pd.Series({"b": float(b), **{k: float(v) for k, v in more.items()}})
    s = pd.Series({"b": float(se), **{k: 0.0 for k in more}})
    return Fit(p, s)


class RLasso(RegressorMixin, BaseEstimator):
    def __init__(self, post: bool = False, iteration: str = "lassopack"):
        self.post = post
        self.iteration = iteration

    def fit(self, X, y):
        self.fit_ = sp.rlasso(np.asarray(X, float), np.asarray(y, float), post=self.post,
                              control={"iteration": self.iteration})
        return self

    def predict(self, X):
        return np.asarray(self.fit_.predict(np.asarray(X, float)), float).ravel()

    @property
    def coef_(self):
        return np.asarray(self.fit_.beta, float).ravel()


class LeastSquares(RegressorMixin, BaseEstimator):
    """``sp.regress`` as a scikit-learn learner, with the minimum-norm solution
    on a rank-deficient design (``collinear="pinv"``).

    It is the notebooks' ``LinearRegression()``. Recent versions of
    scikit-learn count singular values below 1e-6 of the largest one as zero
    (``tol``), which changes the fit of the nearly collinear designs here
    although they have full rank.
    """

    def _frame(self, X):
        X = np.asarray(X, float)
        return pd.DataFrame(X, columns=[f"x{j + 1}" for j in range(X.shape[1])])

    def fit(self, X, y):
        data = self._frame(X)
        formula = "y ~ " + " + ".join(data.columns)
        self.fit_ = sp.regress(formula, data=data.assign(y=np.asarray(y, float)), collinear="pinv")
        return self

    def predict(self, X):
        return np.asarray(self.fit_.predict(self._frame(X)), float).ravel()


class Logit(ClassifierMixin, BaseEstimator):
    def fit(self, X, y):
        self.m_ = LogisticRegression(C=np.inf, solver="newton-cholesky", tol=1e-12,
                                     max_iter=1000).fit(np.asarray(X, float), np.asarray(y))
        self.classes_ = self.m_.classes_
        return self

    def predict_proba(self, X):
        return self.m_.predict_proba(np.asarray(X, float))

    def predict(self, X):
        return self.m_.predict(np.asarray(X, float))


class PinvLS(RegressorMixin, BaseEstimator):
    """``ls_rankdef`` as a scikit-learn learner: ``pinv(X) @ y`` with the cut at
    rounding error. For the gun data, where ``sp.regress(collinear="pinv")``
    also sets aside three directions that are only nearly collinear (singular
    values near 1e-9 of the largest) and gives other predictions.
    """

    def fit(self, X, y):
        X = np.asarray(X, float)
        X = np.column_stack([np.ones(len(X)), X])
        self.coef_ = np.linalg.pinv(X, rcond=max(X.shape) * np.finfo(float).eps) @ np.asarray(y, float)
        return self

    def predict(self, X):
        X = np.asarray(X, float)
        return np.column_stack([np.ones(len(X)), X]) @ self.coef_


def kfold_ids(n: int, k: int, seed: int = 123) -> np.ndarray:
    ids = np.zeros(n, dtype=int)
    for j, (_, test) in enumerate(KFold(n_splits=k, shuffle=True, random_state=seed).split(np.zeros(n))):
        ids[test] = j + 1
    return ids


def crossfit(model, X, y, folds, proba: bool = False) -> np.ndarray:
    """Out-of-fold predictions of ``model`` (fitted on the other folds)."""
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    out = np.zeros(len(y))
    for k in np.unique(folds):
        tr, te = folds != k, folds == k
        m = clone(model).fit(X[tr], y[tr])
        out[te] = m.predict_proba(X[te])[:, 1] if proba else m.predict(X[te])
    return out


def plr(resy, resd):
    """Partialling-out DML estimate and its standard error (the book's formula)."""
    resy, resd = np.asarray(resy, float), np.asarray(resd, float)
    point = np.mean(resy * resd) / np.mean(resd ** 2)
    eps = resy - point * resd
    var = np.mean(eps ** 2 * resd ** 2) / np.mean(resd ** 2) ** 2
    return point, np.sqrt(var / len(resy))


def standardize(X: pd.DataFrame) -> pd.DataFrame:
    """Columns centred and scaled by their standard deviation (divisor n)."""
    X = X.astype(float)
    sd = X.std(ddof=0).replace(0, 1.0)
    return (X - X.mean()) / sd


def ls_rankdef(y, X, hc: str = "hc0"):
    """Least squares on a rank-deficient design, with HC0 or HC3 standard errors.

    The minimum-norm solution (statsmodels' ``pinv``). ``sp.regress`` gives the
    same coefficients with ``collinear="pinv"``, but no robust variance.
    """
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    # singular values below the usual rank tolerance (numpy's matrix_rank) are zero
    pinv = np.linalg.pinv(X, rcond=max(X.shape) * np.finfo(float).eps)
    b = pinv @ y
    e = y - X @ b
    w = e ** 2
    if hc == "hc3":
        h = np.einsum("ij,ji->i", X, pinv)
        w = w / (1 - h) ** 2
    V = (pinv * w) @ pinv.T
    return b, np.sqrt(np.diag(V))
