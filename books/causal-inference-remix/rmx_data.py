"""Load the data of Cunningham's *Causal Inference: The Remix* (2026).

The Remix reads its datasets from Scott Cunningham's public GitHub
repositories, as the 1st edition did::

    use https://github.com/scunning1975/mixtape/raw/master/<file>.dta
    use https://github.com/scunning1975/causal-inference-class/raw/master/hansen_dwi

``read`` and ``read_class`` fetch the same files from a fixed commit of each
repository and keep a copy under ``~/.cache/remix-data`` (override with
``REMIX_CACHE``). Value labels and dates are not converted: variables keep the
numbers Stata uses.

The book's simulations draw with Stata's random number generator, which NumPy
cannot reproduce. The ``draws_*`` functions below draw the same processes once
with NumPy (fixed seeds); the chapter scripts use them, and ``write_csv``
saves them as ``<cache>/csv/<name>.csv`` so that the do-files estimate on
exactly the same numbers. ``python rmx_data.py`` downloads everything and
writes the CSV files.
"""

from __future__ import annotations

import os
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

MIXTAPE = "https://github.com/scunning1975/mixtape/raw/ca4279a87a6f0759f6b6f02841a53bdd68e27d3c/"
CLASS = ("https://github.com/scunning1975/causal-inference-class/raw/"
         "20143dee51505d827f572f444ac93ca9ca5e31da/")
CACHE = Path(os.environ.get("REMIX_CACHE") or Path.home() / ".cache" / "remix-data")

FILES = ["Giffen.dta", "ri.dta", "thornton_hiv.dta", "titanic.dta", "nnmatch_distance.dta",
         "nsw_mixtape.dta", "cps_mixtape.dta", "card.dta", "judge_fe.dta", "Fulton.dta",
         "sasp_panel.dta", "castle.dta", "baker.dta", "texas.dta", "synth_smoking.dta"]
CLASS_FILES = ["hansen_dwi.dta"]


def _fetch(base: str, name: str) -> Path:
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / name
    if not path.exists():
        with urllib.request.urlopen(base + name) as r:
            data = r.read()
        path.write_bytes(data)
    return path


def read(name: str) -> pd.DataFrame:
    """A dataset of scunning1975/mixtape, e.g. ``read("titanic.dta")``."""
    return pd.read_stata(_fetch(MIXTAPE, name), convert_categoricals=False, convert_dates=False)


def read_class(name: str) -> pd.DataFrame:
    """A dataset of scunning1975/causal-inference-class (``hansen_dwi.dta``)."""
    return pd.read_stata(_fetch(CLASS, name), convert_categoricals=False, convert_dates=False)


# --------------------------------------------------------------------------
# Simulations: the book's data-generating processes, drawn once with NumPy
# --------------------------------------------------------------------------

def draws_doctor(seed: int = 20200403, n: int = 100_000) -> pd.DataFrame:
    """perfect_doctor.do / bad_doctor.do: potential life spans with and without a ventilator."""
    rng = np.random.default_rng(seed)
    y0 = np.maximum(rng.normal(9.4, 4, n), 0)
    y1 = np.maximum(rng.normal(10, 4, n), 0)
    return pd.DataFrame({"person": np.arange(1, n + 1), "y0": y0, "y1": y1})


def draws_dag_college(seed: int = 1000, n: int = 10_000) -> pd.DataFrame:
    """Chapter 4, blocking: background -> parental education -> income -> college -> earnings."""
    rng = np.random.default_rng(seed)
    background = rng.normal(size=n)
    pe = 1 + background + rng.normal(size=n)
    income = 1 + 5 * pe + rng.normal(size=n)
    college = 1 + background + pe + income + rng.normal(size=n)
    earnings = 1 + 2 * college + income + rng.normal(size=n)
    return pd.DataFrame({"background": background, "pe": pe, "income": income,
                         "college": college, "earnings": earnings})


def draws_movie_stars(seed: int = 3444, n: int = 2500) -> pd.DataFrame:
    """Chapter 4, collider: beauty and talent, independent draws."""
    rng = np.random.default_rng(seed)
    return pd.DataFrame({"beauty": rng.normal(size=n), "talent": rng.normal(size=n)})


def draws_discrimination(seed: int = 4, n: int = 10_000) -> pd.DataFrame:
    """Chapter 4, discrimination and collider bias (the book sets no seed)."""
    rng = np.random.default_rng(seed)
    female = (rng.uniform(size=n) >= 0.5).astype(float)
    ability = rng.normal(size=n)
    discrimination = female
    occupation = 1 + 2 * ability + 0 * female - 2 * discrimination + rng.normal(size=n)
    wage = 1 - discrimination + occupation + 2 * ability + rng.normal(size=n)
    return pd.DataFrame({"female": female, "ability": ability, "discrimination": discrimination,
                         "occupation": occupation, "wage": wage})


def draws_fwl(seed: int = 1500, n: int = 4000) -> pd.DataFrame:
    """fwl.do: earnings, age and centred GPA; the first 1500 units are treated."""
    rng = np.random.default_rng(seed)
    age = rng.normal(25, 2, n)
    gpa = rng.uniform(1, 4, n)
    gpa = gpa - gpa.mean()
    y0 = 15000 + 0.5 * age + 1.5 * gpa + rng.normal(1000, 250, n)
    y1 = y0 + 1500
    d = (np.arange(n) < 1500).astype(float)
    earnings = d * y1 + (1 - d) * y0
    return pd.DataFrame({"age": age, "gpa": gpa, "y0": y0, "y1": y1, "d": d,
                         "earnings": earnings})


def draws_no_anticipation(seed: int = 20200403) -> pd.DataFrame:
    """na.do: 40 states x 25 firms x 4 years (1990-1993), the upper half of firms treated in 1991."""
    rng = np.random.default_rng(seed)
    state = np.repeat(np.arange(1, 41), 25)
    firms = rng.uniform(0, 5, state.size)
    base = pd.DataFrame({"state": state, "firms": firms})
    # egen id = group(state firms): ids follow the sort order of (state, firms)
    base = base.sort_values(["state", "firms"]).reset_index(drop=True)
    base["id"] = np.arange(1, len(base) + 1)
    df = base.loc[base.index.repeat(4)].reset_index(drop=True)
    df["n"] = np.tile(np.arange(1, 5), len(base))
    df["year"] = 1989 + df["n"]
    df["group"] = (df["id"] >= 500).astype(float)
    df["post"] = (df["year"] >= 1991).astype(float)
    df["post_na"] = (df["year"] >= 1992).astype(float)
    df["e"] = rng.normal(0, 1, len(df))
    df["y0"] = df["firms"] + df["n"] + df["e"]
    df["y1_c"] = df["y0"] + 10 * (df["year"] >= 1991)
    df["y1_d"] = df["y0"] + df["year"].map({1990: 0, 1991: 10, 1992: 20, 1993: 30})
    df["d"] = ((df["year"] >= 1991) & (df["group"] == 1)).astype(float)
    df["y_c"] = df["d"] * df["y1_c"] + (1 - df["d"]) * df["y0"]
    df["y_d"] = df["d"] * df["y1_d"] + (1 - df["d"]) * df["y0"]
    return df


DRAWS = {
    "doctor": draws_doctor,
    "dag_college": draws_dag_college,
    "movie_stars": draws_movie_stars,
    "discrimination": draws_discrimination,
    "fwl": draws_fwl,
    "no_anticipation": draws_no_anticipation,
}


def write_csv() -> None:
    """Write the simulated draws to ``<cache>/csv/<name>.csv`` for the do-files."""
    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    for name, draw in DRAWS.items():
        draw().to_csv(out / f"{name}.csv", index=False, float_format="%.17g")


if __name__ == "__main__":
    for f in FILES:
        read(f)
    for f in CLASS_FILES:
        read_class(f)
    write_csv()
    print(f"data in {CACHE}")
