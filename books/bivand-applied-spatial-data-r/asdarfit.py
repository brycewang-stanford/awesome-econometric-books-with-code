"""Helpers for the StatsPAI version of Bivand, Pebesma and Gómez-Rubio.

- ``read_gal(name)`` reads a GeoDa ``.gal`` neighbour file into a dict
  ``{i: [j, ...]}`` with 0-based ids, the ids ``spdep::read.gal`` uses for
  ``NY_nb.gal`` (the scripts now use ``sp.read_gal``, StatsPAI 1.48.0).
- ``subset_nb(nb, keep)`` is ``spdep``'s ``subset.nb``: the neighbours among
  the kept regions, renumbered 0..m-1.
- ``dense(nb, weights=None)`` is the n x n weights matrix.
- ``to_stata(df, name)`` and ``w_to_stata(M, name)`` write a table and a
  weights matrix (as an edge list ``i, j, w``, 1-based) to
  ``<ASDAR_CACHE>/stata/`` for the Stata reference run, which reads them.
- ``Fit``, ``nums`` and ``sub`` put numbers and parts of fitted models in the
  shape ``tools/compare.py`` compares (see ``books/rey-geographic-data-science/gdsfit.py``).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd

from asdar_data import CACHE, path

STATA = CACHE / "stata"


def read_gal(name: str) -> dict[int, list[int]]:
    lines = [ln for ln in path(name).read_text().splitlines() if ln.strip()]
    nb: dict[int, list[int]] = {}
    k = 1
    while k < len(lines):
        i, c = (int(t) for t in lines[k].split()[:2])
        nb[i] = [int(t) for t in lines[k + 1].split()] if c else []
        k += 2 if c else 1
    return nb


def subset_nb(nb: dict[int, list[int]], keep) -> dict[int, list[int]]:
    keep = [int(i) for i in keep]
    new = {old: new for new, old in enumerate(keep)}
    return {new[i]: sorted(new[j] for j in nb[i] if j in new) for i in keep}


def dense(nb: dict[int, list[int]], weights: Optional[dict[int, list[float]]] = None) -> np.ndarray:
    n = len(nb)
    M = np.zeros((n, n))
    for i, js in nb.items():
        M[i, js] = weights[i] if weights is not None else 1.0
    return M


def row_std(nb: dict[int, list[int]]) -> dict[int, list[float]]:
    return {i: [1.0 / len(js)] * len(js) for i, js in nb.items()}


def s012(M: np.ndarray) -> tuple[float, float, float]:
    """spdep's S0, S1 and S2 of a weights matrix (printed by print.listw)."""
    return (float(M.sum()), float(0.5 * ((M + M.T) ** 2).sum()),
            float(((M.sum(1) + M.sum(0)) ** 2).sum()))


def to_stata(df: pd.DataFrame, name: str) -> None:
    STATA.mkdir(parents=True, exist_ok=True)
    df.to_csv(STATA / f"{name}.csv", index=False, float_format="%.17g")


def w_to_stata(M: np.ndarray, name: str) -> None:
    i, j = np.nonzero(M)
    to_stata(pd.DataFrame({"i": i + 1, "j": j + 1, "w": M[i, j]}), name)


@dataclass
class Fit:
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None


def nums(**values) -> Fit:
    idx = list(values)
    return Fit(pd.Series([float(v) for v in values.values()], index=idx),
               pd.Series(np.zeros(len(idx)), index=idx))


def sub(res, terms, nobs: Optional[int] = None) -> Fit:
    p = pd.Series(res.params, dtype=float)
    s = pd.Series(res.std_errors, dtype=float)
    return Fit(p.reindex(terms), s.reindex(terms), nobs)


def spatial(res, name: str) -> Fit:
    """The spatial parameter alone, under a name compare.py does not set aside."""
    return Fit(pd.Series({"spatial": float(res.params[name])}),
               pd.Series({"spatial": float(res.std_errors[name])}))
