"""Load the data of McNulty, *Handbook of Regression Modeling in People Analytics* (2nd ed.).

The book reads its data from https://peopleanalytics-regression-book.org/data/,
which is served from the ``data/`` folder of the second edition's source
repository (https://github.com/keithmcnulty/regression-handbook-2nd-edition).
This module downloads that folder, at commit 7c01bc8 (pinned below), once
into ``~/.cache/hrpa-data`` (override with ``HRPA_CACHE``). The same data sets
are also in the CRAN package peopleanalyticsdata.

``read("salespeople")`` returns one data set as R's ``read.csv`` reads it
(``Galton`` is tab-separated, as ``read.delim`` reads it): only the string
``NA`` (or an empty field) is missing, so the soccer outcome ``None`` stays a
category, as in R. ``names()`` lists the data sets.

The R code draws random subsamples (``set.seed(123); sample(...)``). R's
random numbers cannot be reproduced in NumPy, so ``draws(name)`` draws the
same kind of subsample once with a fixed NumPy seed; ``write_csv()`` writes
every data set and these draws as CSV files into ``<cache>/csv`` for the
Stata reference runs in ``stata/``.

    python hrpa_data.py      # downloads everything, writes the CSV copies
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

COMMIT = "7c01bc8ee8a11d21feec426750714994cb0de71e"
BASE = ("https://raw.githubusercontent.com/keithmcnulty/regression-handbook-2nd-edition/"
        f"{COMMIT}/data/")
CACHE = Path(os.environ.get("HRPA_CACHE") or Path.home() / ".cache" / "hrpa-data")

# data set -> the chapters (source files) of the 2nd edition that read it
DATASETS = {
    "Galton": "linear_regression (Galton's heights)",
    "salespeople": "basic_r, primer_stats, binomial_logistic_regression, bayesian_inference, other_bayesian_regression",
    "ugtests": "basic_r, linear_regression, bayesian_inference, bayesian_linear_regression",
    "charity_donation": "primer_stats, binomial_logistic_regression",
    "sociological_data": "linear_regression",
    "health_insurance": "multinomial_regression, other_bayesian_regression",
    "managers": "ordinal_regression",
    "soccer": "ordinal_regression, other_bayesian_regression",
    "absenteeism": "poisson_nb, other_bayesian_regression",
    "complaints": "poisson_nb",
    "employee_survey": "hierarchical_data",
    "politics_survey": "hierarchical_data",
    "speed_dating": "hierarchical_data, other_bayesian_regression",
    "job_retention": "survival_analysis, other_bayesian_regression",
    "selection": "causal_inference",
    "employee_performance": "further (exercises)",
    "graduates": "further (exercises)",
    "learning": "further (exercises)",
    "promotion": "further (exercises)",
    "recruiting": "further (exercises)",
    "departure_dates": "in the data folder; no chapter of the 2nd edition reads it",
    "survey_responses": "in the data folder; no chapter of the 2nd edition reads it",
}


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=300) as r:
                return r.read()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def names() -> list[str]:
    return list(DATASETS)


def path(name: str) -> Path:
    if name not in DATASETS:
        raise KeyError(f"{name!r} is not one of {names()}")
    file = "Galton.txt" if name == "Galton" else f"{name}.csv"
    p = CACHE / file
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(BASE + file))
    return p


def fetch_all() -> None:
    for name in DATASETS:
        path(name)


def read(name: str) -> pd.DataFrame:
    # R's read.csv: na.strings = "NA" (and empty numeric fields); "None" is a value
    opts = dict(keep_default_na=False, na_values=["NA", ""])
    if name == "Galton":
        return pd.read_csv(path(name), sep="\t", **opts)
    return pd.read_csv(path(name), **opts)


# Random subsamples of the R code, drawn once in NumPy (seed, rows kept).
# name -> (data set, seed, size, complete cases first?)
DRAWS = {
    "custrate100": ("salespeople", 123, 100, True),   # primer_stats.qmd:280
    "ugtests100": ("ugtests", 123, 100, False),       # bayesian_linear_regression.qmd:92
    "salespeople100": ("salespeople", 123, 100, True),  # other_bayesian_regression.qmd:94
    "health100": ("health_insurance", 124, 100, False),  # other_bayesian_regression.qmd:215
    "soccer100": ("soccer", 125, 100, False),            # other_bayesian_regression.qmd:354
    "absent100": ("absenteeism", 126, 100, False),       # other_bayesian_regression.qmd:446
    # 150 further students, none of them in ugtests100 (bayesian_linear_regression.qmd:647)
    "ugtests150": ("ugtests", 127, 150, False, "ugtests100"),
    "speed1000": ("speed_dating", 128, 1000, True),      # other_bayesian_regression.qmd:590
}


def draws(name: str) -> pd.DataFrame:
    """The subsample ``name`` of ``DRAWS``: rows of the data set (complete
    cases first where the R code drops them), drawn without replacement with
    a fixed NumPy seed, in the order drawn; column ``row`` is the 1-based row
    number in the (complete-case) data. A fifth entry names an earlier
    subsample whose rows are left out of the draw."""
    data, seed, size, complete, *exclude = DRAWS[name]
    d = read(data)
    if complete:
        d = d.dropna()
    d = d.reset_index(drop=True)
    pool = np.arange(len(d))
    if exclude:  # draw from the rows not in an earlier subsample
        pool = np.setdiff1d(pool, draws(exclude[0])["row"].to_numpy() - 1)
    idx = np.random.default_rng(seed).choice(pool, size=size, replace=False)
    out = d.iloc[idx].copy()
    out.insert(0, "row", idx + 1)
    return out.reset_index(drop=True)


def write_csv() -> Path:
    """CSV copies for Stata: every data set and every subsample of ``DRAWS``."""
    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    for name in DATASETS:
        read(name).to_csv(out / f"{name}.csv", index=False, float_format="%.17g")
    for name in DRAWS:
        draws(name).to_csv(out / f"{name}.csv", index=False, float_format="%.17g")
    return out


if __name__ == "__main__":
    fetch_all()
    for name in names():
        print(f"{name:22s} {read(name).shape}")
    print(f"data in {CACHE}; CSV copies for Stata in {write_csv()}")
