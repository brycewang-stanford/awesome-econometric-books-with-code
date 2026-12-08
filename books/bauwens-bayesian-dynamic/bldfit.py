"""Small helpers for the Bauwens–Lubrano–Richard port.

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``. Most of this book's results are posterior moments from a
quadrature (or summaries of sampler draws), which have no standard errors:
``scalars`` packs several of them into one example. The other helpers are
the building blocks of the book's GAUSS programs:

* ``simpson`` and ``trapezoid``: the weights of the book's integration rules;
* ``fixed_weights`` and ``lag_sum``: the ARCH(p) "pond(j)" weights
  2 (p + 1 - j) / (p (p + 1)) and the weighted sum of lagged squares;
* ``hessian`` and ``ml_fit``: a maximum likelihood fit with standard errors
  from the inverse of a central-difference Hessian (observed information);
* ``arch_fit``: ``sp.garch`` in the order and names the book-local
  ``stata/parch.ado`` exports ``arch``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Optional, Sequence

import numpy as np
import pandas as pd
from scipy import optimize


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


def simpson(n: int) -> np.ndarray:
    """Simpson weights 1, 4, 2, ..., 2, 4, 1 (n odd); multiply by h / 3."""
    w = np.where(np.arange(n) % 2 == 1, 4.0, 2.0)
    w[0] = w[-1] = 1.0
    return w


def trapezoid(n: int) -> np.ndarray:
    """Trapezoid weights 0.5, 1, ..., 1, 0.5; multiply by h."""
    w = np.ones(n)
    w[0] = w[-1] = 0.5
    return w


def fixed_weights(p: int) -> np.ndarray:
    """The book's ARCH lag weights w_j = 2 (p + 1 - j) / (p (p + 1)), j = 1..p."""
    j = np.arange(1, p + 1)
    return 2.0 * (p + 1 - j) / (p * (p + 1))


def lag_sum(x2: np.ndarray, p: int) -> np.ndarray:
    """sum_j w_j x2[t - j] for t = p+1..n (GAUSS: pond(j) .* x2[p+1-j:n-j])."""
    n = len(x2)
    w = fixed_weights(p)
    return sum(w[j - 1] * x2[p - j:n - j] for j in range(1, p + 1))


def hessian(f: Callable[[np.ndarray], float], x: np.ndarray, rel: float = 1e-4) -> np.ndarray:
    """Central-difference Hessian of f at x (step rel * max(|x_i|, 1e-3))."""
    x = np.asarray(x, dtype=float)
    k = len(x)
    h = rel * np.maximum(np.abs(x), 1e-3)
    H = np.empty((k, k))
    for i in range(k):
        for j in range(i, k):
            ei = np.zeros(k); ei[i] = h[i]
            ej = np.zeros(k); ej[j] = h[j]
            v = (f(x + ei + ej) - f(x + ei - ej) - f(x - ei + ej) + f(x - ei - ej)) / (4 * h[i] * h[j])
            H[i, j] = H[j, i] = v
    return H


def ml_fit(loglik: Callable[[np.ndarray], float], start: Sequence[float],
           names: Sequence[str], nobs: int, rel: float = 1e-4) -> Fit:
    """Maximise loglik (the sum over observations) from start; standard errors
    from the inverse of the negative Hessian at the maximum (OIM), by central
    differences with steps rel * max(|b_i|, 1e-3)."""
    neg = lambda b: -loglik(b)
    r = optimize.minimize(neg, np.asarray(start, float), method="Nelder-Mead",
                          options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 20000, "maxfev": 40000})
    r = optimize.minimize(neg, r.x, method="BFGS", options={"gtol": 1e-9})
    b = r.x
    for _ in range(20):  # Newton steps polish the maximum
        H = hessian(neg, b)
        g = np.array([(neg(b + e) - neg(b - e)) / (2 * e[i])
                      for i, e in enumerate(np.diag(1e-6 * np.maximum(np.abs(b), 1e-3)))])
        step = np.linalg.solve(H, g)
        b = b - step
        if np.max(np.abs(step) / np.maximum(np.abs(b), 1e-3)) < 1e-10:
            break
    V = np.linalg.inv(hessian(neg, b, rel))
    idx = list(names)
    return Fit(pd.Series(b, index=idx), pd.Series(np.sqrt(np.diag(V)), index=idx), nobs=nobs)


def arch_fit(r) -> Fit:
    """An ``sp.garch`` result (no mean equation) as ``parch`` exports ``arch``."""
    p, s = r.params, r.std_errors
    out = [(f"ARCH_arch{k[6:-1]}", p[k], s[k]) for k in p.index if k.startswith("alpha[")]
    out += [(f"ARCH_garch{k[5:-1]}", p[k], s[k]) for k in p.index if k.startswith("beta[")]
    out.append(("_cons", p["omega"], s["omega"]))  # parch: the first equation's constant
    names = [o[0] for o in out]
    return Fit(pd.Series([float(o[1]) for o in out], index=names),
               pd.Series([float(o[2]) for o in out], index=names), nobs=int(r.n))
