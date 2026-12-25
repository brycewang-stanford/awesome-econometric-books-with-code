"""Shared helpers of the chapter scripts.

* ``Fit``, ``nums``, ``est``: put results that are not models in the shape
  ``tools/compare.py`` reads; the do-files write the same names with the
  book-local ``pnum`` and ``pest``.
* ``folds``: random fold labels 1..K drawn with NumPy (the book's
  ``rep(1:K, each=ceiling(n/K))[sample(1:n)]``); the scripts save them with
  ``bds_data.save`` so that Stata uses the same folds.
* ``lasso_cv``: ``sp.glmnet`` with a fixed penalty path and given folds,
  the form of a cross-validated lasso that Stata can repeat exactly (see
  ``stata/cvlam.ado``), plus the numbers compared.
* ``r2_dev``: the book's ``R2()`` (one minus deviance over null deviance)
  for a Gaussian or binomial outcome.
* ``RLasso``: ``sp.rlasso`` (the plug-in "rigorous" lasso) as a
  scikit-learn regressor, the nuisance learner of ``sp.dml`` that Stata's
  lassopack ``rlasso`` repeats.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd
import statspai as sp
from sklearn.base import BaseEstimator, RegressorMixin


@dataclass
class Fit:
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None


def nums(**values) -> Fit:
    """Several named numbers as one example (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def est(b, se, n: Optional[int] = None, name: str = "est") -> Fit:
    """One estimate and its standard error (term ``est``)."""
    return Fit(pd.Series({name: float(b)}), pd.Series({name: float(se)}), n)


def coefs(fit, names) -> Fit:
    """Selected coefficients and standard errors of a fitted model, by name."""
    return Fit(fit.params[list(names)], fit.std_errors[list(names)], getattr(fit, "nobs", None))


def folds(n: int, k: int, seed: int) -> np.ndarray:
    """Fold labels 1..k in random order, as ``rep(1:k, each=ceiling(n/k))[sample(1:n)]``."""
    rng = np.random.default_rng(seed)
    lab = np.repeat(np.arange(1, k + 1), int(np.ceil(n / k)))[:n]
    return rng.permutation(lab)


def deviance(y, pred, family: str = "gaussian") -> float:
    """The book's ``deviance()``: RSS, or the binomial deviance of probabilities."""
    y, pred = np.asarray(y, float), np.asarray(pred, float)
    if family == "gaussian":
        return float(np.sum((y - pred) ** 2))
    return float(-2 * np.sum(y * np.log(pred) + (1 - y) * np.log(1 - pred)))


def deviance_logit(y, eta) -> float:
    """Binomial deviance from the linear index, computed without rounding the
    probabilities to 0 or 1 (``log(1 + exp(-eta))`` instead of ``log(p)``)."""
    y, eta = np.asarray(y, float), np.asarray(eta, float)
    return float(2 * np.sum(y * np.logaddexp(0, -eta) + (1 - y) * np.logaddexp(0, eta)))


def r2_dev(y, pred, family: str = "gaussian") -> float:
    """The book's ``R2()``: 1 - deviance / null deviance (prediction ``mean(y)``)."""
    y = np.asarray(y, float)
    return 1 - deviance(y, pred, family) / deviance(y, np.full(len(y), y.mean()), family)


def lasso_cv(data: pd.DataFrame, y: str, x: list[str], foldid, *, family: str = "gaussian",
             penalty_factor=None, standardize: bool = True, lambda_min_ratio=None,
             n_lambda: int = 100, tol: float = 1e-12):
    """Cross-validated lasso on a fixed path.

    The path is the one ``sp.glmnet`` builds on the full sample; the folds
    are then fitted at exactly those penalties (``lambda_=``), which is what
    Stata repeats. Returns the ``GlmnetResult`` (selected penalty: CV min).
    ``tol`` is the convergence tolerance of the coordinate descent (Stata's
    ``lasso`` runs with ``tolerance(1e-12)``; ``sp.glmnet``'s default 1e-18
    is slower and matters only for the browser data of chapter 3, where small
    coefficients still move by 7e-4 relative at 1e-12).
    """
    kw = dict(family=family, penalty_factor=penalty_factor, standardize=standardize, tol=tol)
    path = sp.glmnet(data, y, x, cv=False, lambda_min_ratio=lambda_min_ratio,
                     n_lambda=n_lambda, **kw)
    lams = path.path["lambda"].to_numpy()
    return sp.glmnet(data, y, x, lambda_=lams, foldid=np.asarray(foldid), **kw)


def nonzero(coef: pd.Series) -> Fit:
    """The non-zero coefficients of a lasso fit (``GlmnetResult.coef(...)``) as one example."""
    c = coef[coef != 0]
    return nums(**{str(k): v for k, v in c.items()})


def cv_summary(fit, which: str = "min", nzero: bool = True) -> Fit:
    """The numbers of a cross-validated lasso that Stata repeats.

    ``lambda`` and ``cvm`` at the CV minimum (or at the 1se penalty with
    ``which="1se"``), ``nzero`` there (not with ``nzero=False``: on a design
    with exactly collinear columns the number of non-zero coefficients is
    not unique), and ``lambda_1se``.
    """
    cv = fit.cv
    i = int(np.argmin(cv["cvm"].to_numpy()))
    j = int(np.flatnonzero(np.isclose(cv["lambda"].to_numpy(), fit.lambda_1se, rtol=0, atol=0))[0])
    k = i if which == "min" else j
    out = dict(lambda_min=fit.lambda_min, cvm_min=cv["cvm"].iloc[i], lambda_1se=fit.lambda_1se,
               cvm_sel=cv["cvm"].iloc[k])
    if nzero:
        out["nzero_sel"] = cv["nzero"].iloc[k]
    return nums(**out)


class RLasso(RegressorMixin, BaseEstimator):
    """``sp.rlasso`` as a scikit-learn regressor: heteroskedasticity-robust
    penalty loadings, lassopack's iteration, lasso (not post-lasso)
    predictions, as Stata's ``rlasso y x, robust lassopsi`` and
    ``predict, xb lasso``."""

    def __init__(self, post: bool = False):
        self.post = post

    def fit(self, X, y):
        self.fit_ = sp.rlasso(np.asarray(X, float), np.asarray(y, float), post=self.post,
                              control={"iteration": "lassopack"})
        return self

    def predict(self, X):
        return np.asarray(self.fit_.predict(np.asarray(X, float)), float).ravel()
