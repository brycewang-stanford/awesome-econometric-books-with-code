"""Helpers shared by the chapter scripts of Rosenbaum, *Design of Observational Studies*.

* ``Fit`` / ``scalars``: several numbers reported as one example, so that
  ``tools/compare.py`` compares them term by term with the Stata run.
* ``pair_diff``: treated-minus-control differences of matched pairs in the
  order of R's ``y[z == 1] - y[z == 0]``.
* ``rbounds_table``: ``sp.rosenbaum_bounds`` laid out like Stata's
  ``rbounds`` (sig+, sig-, t-hat+, t-hat-, CI+, CI-), one term per cell.
* ``mahal``, ``addcaliper``, ``addalmostexact``, ``fine``: the distance
  builders of the DOS2 package (``original/R/``), written in NumPy because
  StatsPAI does not export them (see the problem report). The rank-based
  Mahalanobis distance ``smahal`` is StatsPAI's own
  ``statspai.matching.two_criteria.rank_mahalanobis``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd
import statspai as sp


@dataclass
class Fit:
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None

    def summary(self) -> str:
        t = pd.DataFrame({"value": self.params})
        return t.to_string() + (f"\nN = {self.nobs}" if self.nobs is not None else "")

    def __repr__(self) -> str:
        return self.summary()


def scalars(**values) -> Fit:
    """Several numbers as one example: term name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def matrix_terms(m: np.ndarray, prefix: str = "d") -> Fit:
    """A matrix as one example, one term per cell: d<row>_<col> (1-based)."""
    out = {}
    for i in range(m.shape[0]):
        for j in range(m.shape[1]):
            out[f"{prefix}{i + 1}_{j + 1}"] = m[i, j]
    return scalars(**out)


def pair_diff(df: pd.DataFrame, y: str, z: str = "z") -> np.ndarray:
    """R's ``y[z == 1] - y[z == 0]``: rows are in pair order, treated and control alternate."""
    t = df.loc[df[z] == 1, y].to_numpy(dtype=float)
    c = df.loc[df[z] == 0, y].to_numpy(dtype=float)
    return t - c


def rbounds_table(d, gammas, zero_method="pratt", alternative="greater", estimates=True):
    """``sp.rosenbaum_bounds`` on pair differences, as Stata ``rbounds`` reports it.

    rbounds prints both one-sided bounds: ``sig+`` is StatsPAI's ``p_upper`` and
    ``sig-`` its ``p_lower`` (alternative "greater"); ``t-hat+``/``t-hat-`` and
    ``CI+``/``CI-`` are ``hl_lower``/``hl_upper`` and ``ci_lower``/``ci_upper`` of
    the two-sided analysis (rbounds' default level .95 is a two-sided 95% interval).
    Bounds below 1e-12 are left out: rbounds computes them as 1 - Phi(z) and
    loses the digits there. Estimates and limits within 1e-6 of zero are left
    out too: both programs find them by root finding and stop at their own
    tolerance (-2.7e-7 in Stata, -3.9e-14 in StatsPAI for an exact zero), so a
    relative difference means nothing there; ``prb.ado`` does the same.
    """
    d = np.asarray(d, dtype=float)
    r = sp.rosenbaum_bounds(d, np.zeros(len(d)), method="wilcoxon", alternative=alternative,
                            gamma_grid=list(gammas), zero_method=zero_method)
    out = {}
    det = r.detail.reset_index(drop=True)
    for k, row in det.iterrows():
        for name, col in (("sigp", "p_upper"), ("sigm", "p_lower")):
            if row[col] > 1e-12:
                out[f"{name}_{k + 1}"] = row[col]
    if estimates:
        e = sp.rosenbaum_bounds(d, np.zeros(len(d)), method="wilcoxon", alternative="two-sided",
                                gamma_grid=list(gammas), zero_method=zero_method,
                                estimates=True).detail.reset_index(drop=True)
        for k, row in e.iterrows():
            for name, col in (("thp", "hl_lower"), ("thm", "hl_upper"),
                              ("cip", "ci_lower"), ("cim", "ci_upper")):
                if abs(row[col]) > 1e-6:
                    out[f"{name}_{k + 1}"] = row[col]
    return r, scalars(**out)


# --- DOS2 distance builders (original/R/*.R) ---------------------------------

def mahal(z, X) -> np.ndarray:
    """``DOS2::mahal``: squared Mahalanobis distances, treated x control, with
    the covariance of the pooled sample (n - 1 denominator) and its
    Moore-Penrose inverse."""
    z = np.asarray(z).astype(bool)
    X = np.asarray(X, dtype=float)
    icov = np.linalg.pinv(np.atleast_2d(np.cov(X, rowvar=False)))
    diff = X[z][:, None, :] - X[~z][None, :, :]
    return np.einsum("tck,kl,tcl->tc", diff, icov, diff)


def smahal(z, X) -> np.ndarray:
    """``DOS2::smahal`` through StatsPAI's rank-based Mahalanobis distance."""
    from statspai.matching.two_criteria import rank_mahalanobis

    return rank_mahalanobis(np.asarray(X, dtype=float), np.asarray(z).astype(bool))


def addcaliper(dmat, z, p, caliper=0.1, penalty=1000.0) -> np.ndarray:
    """``DOS2::addcaliper``: penalty * (|p_t - p_c| - caliper * sd(p)) beyond the caliper."""
    z = np.asarray(z).astype(bool)
    p = np.asarray(p, dtype=float)
    sdp = np.std(p, ddof=1)
    adif = np.abs(p[z][:, None] - p[~z][None, :])
    adif = (adif - caliper * sdp) * (adif > caliper * sdp)
    return dmat + adif * penalty


def addalmostexact(dmat, z, f, mult=10.0) -> np.ndarray:
    """``DOS2::addalmostexact``: add mult * max(dmat) where f differs."""
    z = np.asarray(z).astype(bool)
    f = np.asarray(f)
    return dmat + (f[z][:, None] != f[~z][None, :]) * mult * dmat.max()


def fine(dmat, z, f, mult=100.0) -> np.ndarray:
    """``DOS2::fine``: rows of 'extra' treated units that may only take controls
    of a category in surplus, so that the match is finely balanced on f."""
    z = np.asarray(z).astype(bool)
    f = pd.Categorical(np.asarray(f))
    codes = f.codes
    penalty = mult * dmat.max()
    t1 = np.bincount(codes[z], minlength=len(f.categories))
    t0 = np.bincount(codes[~z], minlength=len(f.categories))
    remove = t0 - t1
    if remove.min() < 0:
        raise ValueError("fine balance is infeasible")
    rows = [dmat]
    for j in range(len(f.categories)):
        who = (codes[~z] != j) * penalty
        rows += [who[None, :]] * int(remove[j])
    return np.vstack(rows)
