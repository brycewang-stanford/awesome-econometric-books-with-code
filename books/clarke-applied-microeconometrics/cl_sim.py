"""Random draws shared by the chapter scripts and the Stata reference runs.

Stata and NumPy draw different random numbers, so every bootstrap and
simulation whose result is compared one number at a time is drawn in Python
once, with a fixed seed (the book's seed where it has one). A chapter script
saves its draws with ``save`` to ``<cache>/sim/`` and its do-file reads them,
so run a chapter script before its do-file. The numbers differ from the
book's printed ones because the generators differ.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

import cl_data

SIM = cl_data.CACHE / "sim"


def save(name: str, df: pd.DataFrame) -> None:
    """Write draws as a Stata file ``<cache>/sim/<name>.dta`` (doubles kept)."""
    SIM.mkdir(parents=True, exist_ok=True)
    df.to_stata(SIM / f"{name}.dta", write_index=False, version=118)


def boot_counts(n: int, reps: int, seed: int) -> np.ndarray:
    """An n x reps matrix of frequency counts: how often row i enters
    bootstrap sample b when n rows are drawn with replacement (``bsample``)."""
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(reps, n))
    counts = np.zeros((n, reps), dtype=np.int16)
    for b in range(reps):
        counts[:, b] = np.bincount(idx[b], minlength=n)
    return counts
