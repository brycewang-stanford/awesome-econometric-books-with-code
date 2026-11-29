"""Data for the StatsPAI edition of Huntington-Klein, *The Effect*.

The book's examples use the datasets of the author's ``causaldata`` package.
The Stata (``.dta``) versions are downloaded once from
https://github.com/NickCH-K/causaldata into ``~/.cache/effect-data`` (or
``$EFFECT_CACHE``). ``auto.dta`` (Chapter 15) is Stata's example data, downloaded
from Stata Press (the same file as ``sysuse auto``).

The simulations of Chapter 15 and the event-study example of Chapter 17 draw
random numbers. Stata's and NumPy's generators differ, so the draws are made
here once, with fixed seeds, and written to CSV files that both programs read.
"""

from __future__ import annotations

import os
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

CACHE = Path(os.environ.get("EFFECT_CACHE") or Path.home() / ".cache" / "effect-data")
BASE = "https://raw.githubusercontent.com/NickCH-K/causaldata/main/Stata/"
DATASETS = ["Mroz", "restaurant_inspections", "black_politicians", "gapminder", "google_stock",
            "organ_donations", "social_insure", "gov_transfers", "mortgages",
            "gov_transfers_density", "ccdrug"]
REPS = 500


def path(name: str) -> Path:
    """Local path of one dataset, downloading it on first use."""
    out = CACHE / f"{name}.dta"
    if not out.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        url = "https://www.stata-press.com/data/r18/auto.dta" if name == "auto" else f"{BASE}{name}.dta"
        # Stata Press refuses urllib's default client name
        request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(request, timeout=300) as response:
            out.write_bytes(response.read())
    return out


def read_data(name: str) -> pd.DataFrame:
    """One dataset with numeric columns as float64 (``.dta`` integer columns overflow
    when squared) and value labels kept as numbers."""
    d = pd.read_stata(path(name), convert_categoricals=False)
    for c in d.columns:
        if pd.api.types.is_numeric_dtype(d[c]) and not pd.api.types.is_datetime64_any_dtype(d[c]):
            d[c] = d[c].astype(float)
    return d


def draws(name: str, n: int, columns: dict, seed: int, reps: int = 1) -> Path:
    """Random draws written once: columns rep, i and one per entry of ``columns``
    ("uniform", "normal" or "bit")."""
    out = CACHE / f"sim_{name}.csv"
    if not out.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        rng = np.random.default_rng(seed)
        data = {"rep": np.repeat(np.arange(1, reps + 1), n), "i": np.tile(np.arange(1, n + 1), reps)}
        for col, dist in columns.items():
            if dist == "uniform":
                data[col] = rng.random(reps * n).round(10)
            elif dist == "normal":
                data[col] = rng.standard_normal(reps * n).round(10)
            elif dist == "bit":
                data[col] = rng.integers(0, 2, reps * n)
            else:
                raise ValueError(dist)
        pd.DataFrame(data).to_csv(out, index=False)
    return out


# name: (n, columns, seed, reps)
SIMULATIONS = {
    "ch15_xy": (500, {"u1": "uniform", "u2": "uniform", "e": "normal"}, 1501, 1),
    "ch15_panel": (500, {"w1": "normal", "w2": "normal", "ex": "normal", "ey": "normal"}, 1502, 1),
    "ch15_clus": (1000, {"w": "normal", "c": "normal", "ex": "normal", "ey": "normal"}, 1503, REPS),
    "ch15_tails": (1000, {"x": "normal", "e": "normal"}, 1504, REPS),
    "ch15_bias": (2000, {"w": "normal", "ex": "normal", "ey": "normal"}, 1505, 200),
    "ch15_power": (2000, {"w": "normal", "girl": "bit", "u": "uniform", "e": "normal"}, 1506, REPS),
    "ch17_group": (100, {"e": "normal"}, 1701, 1),
}


def sim_path(name: str) -> Path:
    n, columns, seed, reps = SIMULATIONS[name]
    return draws(name, n, columns, seed, reps)


if __name__ == "__main__":
    for nm in DATASETS:
        print(nm, path(nm).stat().st_size)
    for nm in SIMULATIONS:
        print(nm, sim_path(nm))
