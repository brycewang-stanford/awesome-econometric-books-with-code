"""Helpers for the Henderson and Parmeter chapter scripts.

``tools/compare.py`` compares an example term by term when it has
``params`` and ``std_errors``. A kernel estimate is a vector (a density or
a regression function at the sample points), so ``vec`` stores it as one
example with terms ``p1 … pn``; the do-files write the same terms with the
book-local ``pvec`` helper. ``scalars`` stores several plain numbers.

The rest are the numbers both sides must share:

* bandwidths chosen by the authors' criteria (rule of thumb, likelihood
  and least-squares cross-validation, direct plug-in), translated from
  ``original/sourcecode/chapter2.code.R`` and ``chapter5.code.R`` to NumPy.
  The authors search from the rule of thumb, and StatsPAI 1.48.0's
  ``sp.kdensity(bw_method="lscv" | "lcv")`` can land on another minimum
  (3 of 16 cases), so the density bandwidths are computed here once and
  handed to both StatsPAI and Stata as fixed numbers. The local-linear
  LSCV bandwidth comes from ``sp.lpoly(bandwidth="cv")``;
  ``llls_lscv_bw`` only prints the authors' value next to it;
* the wild-bootstrap multipliers (Mammen's two-point distribution, as in
  the authors' code), drawn once with NumPy and written to
  ``<cache>/derived`` so that Stata loops over the same draws.

Nothing here estimates anything the book reports: every reported estimate
comes from StatsPAI.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

from anp_data import derived


@dataclass
class Fit:
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None

    def summary(self) -> str:
        t = pd.DataFrame({"coef": self.params, "se": self.std_errors})
        return t.to_string() + (f"\nN = {self.nobs}" if self.nobs is not None else "")

    def __repr__(self) -> str:
        return self.summary()


def scalars(**values) -> Fit:
    """Several numbers as one example: term name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def vec(values, prefix: str = "p") -> Fit:
    """A vector (density or fit at the sample points) as one example, terms p1..pn."""
    v = np.asarray(values, dtype=float)
    idx = [f"{prefix}{i + 1}" for i in range(len(v))]
    return Fit(pd.Series(v, index=idx), pd.Series(0.0, index=idx))


def sd(x) -> float:
    return float(np.std(np.asarray(x, dtype=float), ddof=1))


# ---- kernels of the book (chapter2.code.R) ---------------------------------
def kk(u, kernel):
    u = np.asarray(u, dtype=float)
    if kernel == "gaussian":
        return np.exp(-0.5 * u**2) / np.sqrt(2 * np.pi)
    if kernel == "epanechnikov":
        return np.where(np.abs(u) <= 1, 0.75 * (1 - u**2), 0.0)
    if kernel == "biweight":
        return np.where(np.abs(u) <= 1, (15 / 16) * (1 - u**2) ** 2, 0.0)
    raise ValueError(kernel)


def kk_conv(u, kernel):
    """Convolution kernels used by the LSCV criterion."""
    a = np.abs(np.asarray(u, dtype=float))
    if kernel == "gaussian":
        return np.exp(-0.25 * a**2) / np.sqrt(4 * np.pi)
    if kernel == "epanechnikov":
        return np.where(a <= 2, (3 / 160) * (2 - a) ** 3 * (a**2 + 6 * a + 4), 0.0)
    if kernel == "biweight":
        return np.where(a <= 2, (5 / 3584) * (2 - a) ** 5 * (a**4 + 10 * a**3 + 36 * a**2 + 40 * a + 16), 0.0)
    raise ValueError(kernel)


# rule-of-thumb constants of the book's kdensity(): c * sd * n^(-1/5)
ROT_C = {"epanechnikov": 2.345, "biweight": 2.778, "gaussian": 1.059}


def rot(x, c: float = 1.06) -> float:
    x = np.asarray(x, dtype=float)
    return c * sd(x) * len(x) ** (-0.2)


def _minimise(f, start: float, upper: float) -> float:
    """The authors minimise with ``bobyqa`` from the rule of thumb on
    [0, upper], a local search. Here: walk downhill from the rule of thumb on
    a grid of 800 points over (0, upper] to the first local minimum, then
    refine it with Brent's method."""
    grid = np.linspace(upper / 800, upper, 800)
    with np.errstate(all="ignore"):
        vals = np.array([f(h) for h in grid])
    vals = np.where(np.isfinite(vals), vals, np.inf)  # degenerate (too small) bandwidths
    j = int(np.argmin(np.abs(grid - start)))
    while True:
        left = vals[j - 1] if j > 0 else np.inf
        right = vals[j + 1] if j < len(grid) - 1 else np.inf
        if left < vals[j] and left <= right:
            j -= 1
        elif right < vals[j]:
            j += 1
        else:
            break
    lo, hi = grid[max(j - 1, 0)], grid[min(j + 1, len(grid) - 1)]
    with np.errstate(all="ignore"):
        r = minimize_scalar(f, bounds=(lo, hi), method="bounded", options={"xatol": 1e-12})
    return float(r.x)


def lcv_bw(x, kernel: str) -> float:
    """Likelihood cross-validation (chapter2.code.R ``lcv``)."""
    x = np.asarray(x, dtype=float)
    n = len(x)
    d = x[:, None] - x[None, :]

    def f(h):
        K = kk(d / h, kernel)
        np.fill_diagonal(K, 0.0)
        dens = K.sum(axis=0) / ((n - 1) * h)
        with np.errstate(divide="ignore"):
            return float(np.mean(-np.log(dens))) if np.all(dens > 0) else np.inf

    return _minimise(f, rot(x, ROT_C[kernel]), 5 * sd(x))


def lscv_bw(x, kernel: str) -> float:
    """Least-squares cross-validation (chapter2.code.R ``lscv``)."""
    x = np.asarray(x, dtype=float)
    n = len(x)
    d = x[:, None] - x[None, :]

    def f(h):
        K = kk(d / h, kernel)
        np.fill_diagonal(K, 0.0)
        K1 = kk_conv(d / h, kernel)
        return float(K1.sum() / (n**2 * h) - 2 * K.sum() / (n * (n - 1) * h))

    return _minimise(f, rot(x, ROT_C[kernel]), 5 * sd(x))


def dpi_bw(x) -> float:
    """The authors' one-step direct plug-in bandwidth (chapter2.code.R ``dpi``),
    translated line by line, including what their comments call incorrect."""
    x = np.asarray(x, dtype=float)
    s, n = sd(x), len(x)
    rf6 = -15 / (16 * s**7 * np.sqrt(np.pi))
    h_carrot = ((-2) * (3 / np.sqrt(2 * np.pi)) / (rf6 * n)) ** (1 / 7)
    u = (x[:, None] - x[None, :]) / h_carrot
    k4 = (u**4 - 6 * u**2 + 3) * np.exp(-0.5 * u**2) / np.sqrt(2 * np.pi)
    rf2 = k4.sum() / (n * n * h_carrot ** (-3))
    return float(((1 / np.sqrt(2 * np.pi)) / (rf2 * n)) ** (1 / 5))


def llls_lscv_bw(y, x) -> float:
    """LSCV bandwidth of the local-linear estimator with a Gaussian kernel
    (chapter5.code.R ``llls.lscv``, one regressor)."""
    y, x = np.asarray(y, float), np.asarray(x, float)
    d = x[None, :] - x[:, None]  # row j: x_i - x_j

    def f(h):
        K = kk(d / h, "gaussian")
        np.fill_diagonal(K, 0.0)
        s0, s1, s2 = K.sum(1), (K * d).sum(1), (K * d**2).sum(1)
        t0, t1 = (K * y).sum(1), (K * d * y).sum(1)
        m = (s2 * t0 - s1 * t1) / (s0 * s2 - s1**2)
        return float(np.mean((y - m) ** 2))

    return _minimise(f, rot(x), 5 * sd(x))


# ---- wild bootstrap --------------------------------------------------------
A = (1 - np.sqrt(5)) / 2
B = (1 + np.sqrt(5)) / 2
PROB_A = (np.sqrt(5) + 1) / (2 * np.sqrt(5))


def mammen(n: int, reps: int, seed: int = 123456) -> np.ndarray:
    """n x reps matrix of Mammen's multipliers (a with prob. (sqrt5+1)/(2 sqrt5), else b)."""
    u = np.random.default_rng(seed).uniform(size=(n, reps))
    return np.where(u <= PROB_A, A, B)


def save_derived(name: str, frame: pd.DataFrame) -> None:
    frame.to_csv(derived() / f"{name}.csv", index=False, float_format="%.17g")


def nearest(values, targets):
    """Index of the observation closest to each target (R's which.min(abs(...)))."""
    v = np.asarray(values, float)
    return [int(np.argmin(np.abs(t - v))) for t in targets]


def summary4(v):
    """mean and the 25/50/75% quantiles (R's quantile, type 7)."""
    v = np.asarray(v, float)
    return [float(v.mean()), *np.quantile(v, [0.25, 0.5, 0.75])]
