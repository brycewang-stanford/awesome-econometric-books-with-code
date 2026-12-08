"""Helpers for the chapter scripts of Huber's *Causal Analysis*.

``tools/compare.py`` compares an example term by term when it has ``params``
and ``std_errors``. ``nums`` wraps several named numbers, in the order the
book-local Stata helper ``stata/pnum.ado`` writes them; ``est`` wraps one
estimate with its standard error (``stata/pest.ado``).

The book bootstraps several estimators (``boot(..., R = 1999)``,
``treatweight(..., boot = 999)``, ``lateweight(..., boot = 299)``). R, Stata
and NumPy draw different resamples, so ``boot_indices`` draws them once with
NumPy (a fixed seed per example) and writes them, as frequency weights
``w1 ... wR``, to ``<cache>/boot/<name>.dta``; the chapter scripts pass the
same indices to ``sp.bootstrap(..., indices=)`` and the do-files loop over
the weights, so both programs re-estimate on the same resamples.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd

from hca_data import CACHE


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


def boot_indices(name: str, n: int, reps: int, seed: int) -> np.ndarray:
    """``reps`` resamples of ``n`` rows (0-based positions, shape ``(reps, n)``);
    the frequency weights go to ``<cache>/boot/<name>.dta`` for Stata."""
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(reps, n))
    out = CACHE / "boot" / f"{name}.dta"
    label = f"seed {seed} n {n} reps {reps}"
    if out.exists():
        with pd.io.stata.StataReader(out) as reader:
            if reader.data_label != label:  # drawn with other settings: draw again
                out.unlink()
    if not out.exists():
        out.parent.mkdir(parents=True, exist_ok=True)
        counts = np.stack([np.bincount(row, minlength=n) for row in idx], axis=1)
        dtype = np.int8 if counts.max() < 100 else np.int16
        w = pd.DataFrame(counts.astype(dtype), columns=[f"w{r + 1}" for r in range(reps)])
        w.insert(0, "obs", np.arange(1, n + 1, dtype=np.int32))
        tmp = out.with_suffix(".part.dta")
        w.to_stata(tmp, write_index=False, version=118, data_label=label)
        tmp.replace(out)
    return idx
