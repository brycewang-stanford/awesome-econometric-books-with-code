"""Helpers for the Gerber and Green chapter scripts.

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``. The helpers here put plain numbers in that shape, as the
book-local Stata helpers in ``stata/`` export them:

* ``scalars(name=value, ...)``: several numbers as one example (``pnum``);
* ``bse(names, b, se)``: estimates with standard errors (``pbse``);
* ``ttest_fit``: an ``sp.ttest`` result as ``pttest`` exports ``ttest``;
* ``sim_path`` / ``write_matrix``: files that the chapter scripts draw once
  (assignment matrices, simulated data) and that the Stata reference run
  reads. They sit in ``<cache>/sim`` next to the book's data
  (``~/.cache/ffe-data`` or ``$FFE_CACHE``): the scripts write them, Stata
  only reads them.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd

from ffe_data import CACHE


@dataclass
class Fit:
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None

    def summary(self) -> str:
        t = pd.DataFrame({"value": self.params, "se": self.std_errors})
        return t.to_string() + (f"\nN = {self.nobs}" if self.nobs is not None else "")

    def __repr__(self) -> str:
        return self.summary()


def scalars(**values) -> Fit:
    """Several numbers as one example: name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def bse(names, b, se) -> Fit:
    """Estimates and standard errors under the given names."""
    idx = list(names)
    return Fit(pd.Series(np.asarray(b, float), index=idx), pd.Series(np.asarray(se, float), index=idx))


def ttest_fit(r) -> Fit:
    """An ``sp.ttest`` result as ``pttest`` exports Stata's ``ttest``:
    the difference mean(group 0) - mean(group 1), t, df and the three p-values."""
    return scalars(diff=r.estimate, t=r.statistic, df=r.df, p_less=r.pvalue_less,
                   p_two=r.pvalue, p_greater=r.pvalue_greater)


def sim_path(name: str) -> Path:
    p = CACHE / "sim"
    p.mkdir(parents=True, exist_ok=True)
    return p / name


def write_matrix(name: str, m: np.ndarray, prefix: str = "p") -> Path:
    """Write a units x draws 0/1 (or numeric) matrix as CSV, columns p1..pK."""
    m = np.asarray(m)
    df = pd.DataFrame(m, columns=[f"{prefix}{j + 1}" for j in range(m.shape[1])])
    path = sim_path(name)
    fmt = "%d" if np.issubdtype(m.dtype, np.integer) else "%.17g"
    df.to_csv(path, index=False, float_format=None if fmt == "%d" else "%.17g")
    return path


def write_draws(name: str, m: np.ndarray) -> Path:
    """Write a units x draws 0/1 matrix with one draw per row (columns u1..un),
    the shape Stata reads fastest when there are many draws."""
    m = np.asarray(m, dtype=np.int8).T
    path = sim_path(name)
    header = ",".join(f"u{j + 1}" for j in range(m.shape[1]))
    np.savetxt(path, m, fmt="%d", delimiter=",", header=header, comments="")
    return path


def cluster_draws(n_clusters: int, n_treated: int, reps: int, seed: int) -> np.ndarray:
    """``reps`` complete random assignments of ``n_treated`` of ``n_clusters`` (clusters x reps)."""
    rng = np.random.default_rng(seed)
    base = np.r_[np.ones(n_treated, np.int8), np.zeros(n_clusters - n_treated, np.int8)]
    return np.column_stack([rng.permutation(base) for _ in range(reps)])


def blocked_draws(blocks, z, reps: int, seed: int) -> np.ndarray:
    """``reps`` random assignments that permute ``z`` within each block (units x reps)."""
    rng = np.random.default_rng(seed)
    blocks, z = np.asarray(blocks), np.asarray(z)
    groups = [np.flatnonzero(blocks == b) for b in pd.unique(blocks)]
    out = np.zeros((len(z), reps), np.int8)
    for j in range(reps):
        for idx in groups:
            out[idx, j] = rng.permutation(z[idx])
    return out


def complete_assignments(n: int, n1: int) -> np.ndarray:
    """Every complete random assignment of n1 of n units (units x assignments),
    in the lexicographic order of the treated sets."""
    cols = []
    for s in combinations(range(n), n1):
        z = np.zeros(n, dtype=np.int8)
        z[list(s)] = 1
        cols.append(z)
    return np.column_stack(cols)


def blocked_assignments(blocks: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Every assignment that keeps the number of treated units of each block."""
    blocks = np.asarray(blocks)
    parts = []
    for b in pd.unique(blocks):
        idx = np.flatnonzero(blocks == b)
        parts.append((idx, complete_assignments(len(idx), int(np.asarray(z)[idx].sum()))))
    cols = []

    def rec(k, cur):
        if k == len(parts):
            cols.append(cur.copy())
            return
        idx, A = parts[k]
        for j in range(A.shape[1]):
            cur[idx] = A[:, j]
            rec(k + 1, cur)

    rec(0, np.zeros(len(blocks), dtype=np.int8))
    return np.column_stack(cols)
