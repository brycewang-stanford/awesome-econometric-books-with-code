"""Load the data of Arel-Bundock, *Model to Meaning* (CRC Press, 2026).

The book reads its data with ``marginaleffects::get_dataset()`` (R) or
``marginaleffects.get_dataset()`` (Python), which download Parquet files from
https://marginaleffects.com/data/ . The same files, with a CSV copy of each,
are kept in the ``website/data/`` folder of the GitHub repository
``vincentarelbundock/marginaleffects``; ``read`` downloads the CSV copies from
a fixed commit of that repository (no Parquet reader is needed) and keeps them
in ``~/.cache/m2m-data`` (override with ``M2M_CACHE``). Chapter 6 also uses
``palmerpenguins::penguins``, which ``get_dataset("penguins",
"palmerpenguins")`` takes from Rdatasets; ``read("penguins")`` downloads it
from a fixed commit of ``vincentarelbundock/Rdatasets``.

    from m2m_data import read, names
    dat = read("thornton")     # Thornton (2008), HIV test results and incentives

The CSV files lose the factor levels that the Parquet files carry. ``read``
restores the orders the book's output shows (``agecat``: ``<18``, ``18 to
35``, ``>35``; ``education``: ``No HS`` ... ``Post grad``; ``affairs``, an
ordered factor: ``0``, ``1``, ``2``, ``3``, ``4-10``, ``>10``), so that the
reference levels and the order of ``by`` groups are those of the book.

The book's two simulations (Chapter 7, a logistic model with a million
draws; Chapter 14, a small linear model) draw with R's random number
generator, which NumPy cannot reproduce. ``draws_*`` draw the same processes
once with NumPy (fixed seeds); the chapter scripts use them, and
``write_csv`` saves them in ``<cache>/csv/`` for the do-files in ``stata/``,
so that both programs estimate on the same numbers. ``python m2m_data.py``
downloads everything and writes those files.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ME = ("https://github.com/vincentarelbundock/marginaleffects/raw/"
      "9f1e266e1138014c7c5ea2e66e47b2b1e67a9905/website/data/")
RDATASETS = ("https://github.com/vincentarelbundock/Rdatasets/raw/"
             "1dcc2bf5f955cc1224a3e1307256e1fe86b68dae/csv/")
CACHE = Path(os.environ.get("M2M_CACHE") or Path.home() / ".cache" / "m2m-data")

# data set -> URL of its CSV copy
DATASETS = {name: ME + f"{name}.csv" for name in (
    "thornton", "affairs", "lottery", "factorial_01", "interaction_01", "interaction_02",
    "interaction_03", "interaction_04", "polynomial_01", "polynomial_02", "ces_survey",
    "ces_demographics", "airbnb", "military")}
DATASETS["penguins"] = RDATASETS + "palmerpenguins/penguins.csv"

# factor levels in the order of the book's Parquet files
LEVELS = {
    "thornton": {"agecat": ["<18", "18 to 35", ">35"]},
    "affairs": {"affairs": ["0", "1", "2", "3", "4-10", ">10"]},
    "ces_survey": {"education": ["No HS", "High school", "Some college", "2 year", "4 year",
                                 "Post grad"]},
    "ces_demographics": {"education": ["No HS", "High school", "Some college", "2 year",
                                       "4 year", "Post grad"]},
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
    """The data sets the book loads."""
    return list(DATASETS)


def path(name: str) -> Path:
    """The cached CSV file of data set ``name``, downloaded on first use."""
    p = CACHE / f"{name}.csv"
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(DATASETS[name]))
    return p


def read(name: str) -> pd.DataFrame:
    """Data set ``name`` as the book loads it (factor levels restored)."""
    df = pd.read_csv(path(name))
    if name == "penguins":
        df = df.drop(columns="rownames")
    for col, levels in LEVELS.get(name, {}).items():
        # the number of affairs is an ordered factor (the outcome of an ordered probit)
        df[col] = pd.Categorical(df[col].astype(str), categories=levels,
                                 ordered=(col == "affairs"))
    return df


def fetch_all() -> None:
    for name in DATASETS:
        path(name)


# --------------------------------------------------------------------------
# Simulations: the book's data-generating processes, drawn once with NumPy
# --------------------------------------------------------------------------

def draws_logit(seed: int = 48103, n: int = 1_000_000) -> pd.DataFrame:
    """Chapter 7.1.2: X ~ N(0, 2^2), Pr(Y = 1) = logistic(-1 + 0.5 X)."""
    rng = np.random.default_rng(seed)
    x = rng.normal(0, 2, n)
    y = (rng.uniform(size=n) < 1 / (1 + np.exp(-(-1 + 0.5 * x)))).astype(int)
    return pd.DataFrame({"Y": y, "X": x})


def draws_delta(seed: int = 48103, n: int = 100) -> pd.DataFrame:
    """Chapter 14.1: Y = X + 0.5 Z + e, all standard normal."""
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    z = rng.normal(size=n)
    y = x + 0.5 * z + rng.normal(size=n)
    return pd.DataFrame({"Y": y, "X": x, "Z": z})


DRAWS = {"logit_sim": draws_logit, "delta_sim": draws_delta}


def write_csv() -> None:
    """Write the simulated draws to ``<cache>/csv/<name>.csv`` for the do-files."""
    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    for name, draw in DRAWS.items():
        draw().to_csv(out / f"{name}.csv", index=False, float_format="%.17g")


if __name__ == "__main__":
    fetch_all()
    write_csv()
    print(f"data in {CACHE}")
