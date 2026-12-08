"""Shared pieces of the HISP chapters (Gertler et al., *Impact Evaluation in Practice*).

* ``CONTROLS``: the eleven household controls, in the order the World Bank
  do-file lists them (keep the Stata do-files in the same order);
* ``hisp()``: ``evaluation.dta`` with every column as float64 (the file
  stores floats; Stata computes in double on the same values);
* ``wide()``: one row per household, as the do-file's matching section
  reshapes it (baseline covariates, health expenditures of both rounds);
* ``match_order()`` / ``boot_draws()``: the random sort order before
  ``psmatch2`` and the bootstrap resamples, drawn once in NumPy with a
  fixed seed (Stata reads the same draws from the CSV files that
  ``python iep_data.py`` writes);
* ``Fit`` / ``scalars``: several numbers as one example for
  ``tools/compare.py``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd

from iep_data import read

CONTROLS = ["age_hh", "age_sp", "educ_hh", "educ_sp", "female_hh", "indigenous",
            "hhsize", "dirtfloor", "bathroom", "land", "hospital_distance"]
RHS = " + ".join(CONTROLS)

MATCH_SEED = 100      # the do-file's `set seed 100` (NumPy draws, not Stata's)
BOOT_SEED = 100
BOOT_REPS = 50        # Stata's default number of bootstrap replications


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


def hisp() -> pd.DataFrame:
    return read("evaluation").astype("float64")


def wide(d: Optional[pd.DataFrame] = None) -> pd.DataFrame:
    """One row per household, as the do-file's matching section builds it.

    ``reshape wide health_expenditures age_hh age_sp educ_hh educ_sp hospital,
    i(household_identifier) j(round)``, then the follow-up copies of the
    covariates are dropped and the baseline ones keep their names. The other
    columns are constant within a household. Rows are sorted by household
    (as ``reshape wide`` leaves them).
    """
    d = hisp() if d is None else d
    tv = ["health_expenditures", "age_hh", "age_sp", "educ_hh", "educ_sp", "hospital"]
    w = d.pivot(index="household_identifier", columns="round", values=tv)
    w.columns = [f"{a}{int(b)}" for a, b in w.columns]
    other = [c for c in d.columns if c not in tv + ["round", "household_identifier"]]
    w = d.groupby("household_identifier")[other].first().join(w).reset_index()
    w = w.drop(columns=["age_hh1", "age_sp1", "educ_hh1", "educ_sp1", "hospital1"])
    w = w.rename(columns={"age_hh0": "age_hh", "age_sp0": "age_sp", "educ_hh0": "educ_hh",
                          "educ_sp0": "educ_sp", "hospital0": "hospital"})
    return w


def match_order(w: pd.DataFrame) -> pd.DataFrame:
    """``w`` (sorted by household) in a random order: the do-file's
    ``set seed 100; generate u = runiform(); sort u``, with NumPy's draws."""
    u = np.random.default_rng(MATCH_SEED).random(len(w))
    return w.assign(u=u).sort_values("u", kind="mergesort").reset_index(drop=True)


def boot_draws(n: int) -> np.ndarray:
    """``BOOT_REPS`` x ``n`` row positions (0-based) drawn with replacement."""
    rng = np.random.default_rng(BOOT_SEED)
    return rng.integers(0, n, size=(BOOT_REPS, n))


def first_appearance(d: pd.DataFrame) -> pd.Series:
    """Households in the order they first appear in ``evaluation.dta``: the row
    order of R's ``pivot_wider``, which MatchIt sees."""
    return d["household_identifier"].drop_duplicates().reset_index(drop=True)
