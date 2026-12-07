"""Load the data of McNulty, *Handbook of Regression Modeling in People Analytics* (2nd ed.).

The book reads its data from https://peopleanalytics-regression-book.org/data/,
which is served from the ``data/`` folder of the second edition's source
repository (https://github.com/keithmcnulty/regression-handbook-2nd-edition).
This module downloads that folder, at commit 7c01bc8 (pinned below), once
into ``~/.cache/hrpa-data`` (override with ``HRPA_CACHE``). The same data sets
are also in the CRAN package peopleanalyticsdata.

``read("salespeople")`` returns one data set as R's ``read.csv`` reads it
(``Galton`` is tab-separated, as ``read.delim`` reads it). ``names()`` lists
the data sets.

    python hrpa_data.py      # downloads everything and lists the data sets
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import pandas as pd

COMMIT = "7c01bc8ee8a11d21feec426750714994cb0de71e"
BASE = ("https://raw.githubusercontent.com/keithmcnulty/regression-handbook-2nd-edition/"
        f"{COMMIT}/data/")
CACHE = Path(os.environ.get("HRPA_CACHE", Path.home() / ".cache" / "hrpa-data"))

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
    if name == "Galton":
        return pd.read_csv(path(name), sep="\t")
    return pd.read_csv(path(name))


if __name__ == "__main__":
    fetch_all()
    for name in names():
        print(f"{name:22s} {read(name).shape}")
    print(f"data in {CACHE}")
