"""Load the data of Gelman, Hill and Vehtari, *Regression and Other Stories*
(Cambridge University Press, 2020).

The authors publish the data with their code in the GitHub repository
avehtari/ROS-Examples, one folder per example. This module downloads the
files it needs from a fixed commit (``COMMIT`` below), once, into
``~/.cache/ros-data`` (override with ``ROS_CACHE``).

``read(name)`` returns the data set as R's ``read.csv``/``read.table`` in the
book's code reads it (a DataFrame); ``names()`` lists them.
``python ros_data.py`` downloads everything and writes CSV copies for Stata
(``<cache>/csv/<name>.csv``, full precision) with ``write_csv()``.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import pandas as pd

COMMIT = "d35682d03d508e19ab60131e5c123643aac32bc9"   # master of 2025-05-18
BASE = f"https://raw.githubusercontent.com/avehtari/ROS-Examples/{COMMIT}/"
CACHE = Path(os.environ.get("ROS_CACHE", Path.home() / ".cache" / "ros-data"))

# name -> (path in the repository, how R reads it)
FILES = {
    "hibbs": ("ElectionsEconomy/data/hibbs.dat", "table"),
    "earnings": ("Earnings/data/earnings.csv", "csv"),
    "heights": ("PearsonLee/data/Heights.txt", "table"),
    "kidiq": ("KidIQ/data/kidiq.csv", "csv"),
    "congress": ("Congress/data/congress.csv", "csv"),
    "beauty": ("Beauty/data/beauty.csv", "csv"),
    "introclass": ("Introclass/data/gradesW4315.dat", "table"),
    "newcomb": ("Newcomb/data/newcomb.txt", "table"),
    "unemp": ("Unemployment/data/unemp.txt", "table"),
    "mesquite": ("Mesquite/data/mesquite.dat", "table"),
    "nes": ("NES/data/nes.txt", "table"),
    "wells": ("Arsenic/data/wells.csv", "csv"),
    "roaches": ("Roaches/data/roaches.csv", "csv_rownames"),
    "storable2": ("Storable/data/2playergames.csv", "csv"),
    "golf": ("Golf/data/golf.txt", "table_skip2"),
    "electric": ("ElectricCompany/data/electric.csv", "csv_rownames"),
    "sesame": ("Sesame/data/sesame.csv", "csv"),
    "chile": ("ChileSchools/data/chile.csv", "csv"),
}


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=600) as r:
                return r.read()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def names() -> list[str]:
    return list(FILES)


def path(name: str) -> Path:
    rel = FILES[name][0]
    p = CACHE / rel
    if not p.exists():
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(BASE + rel))
    return p


def read(name: str) -> pd.DataFrame:
    p, how = path(name), FILES[name][1]
    if how == "csv":
        return pd.read_csv(p)
    if how == "csv_rownames":          # R's write.csv row names: drop them
        return pd.read_csv(p, index_col=0).reset_index(drop=True)
    skip = 2 if how == "table_skip2" else 0
    df = pd.read_csv(p, sep=r"\s+", skiprows=skip, na_values="NA")
    if name == "nes":                  # header one field short: row names
        df = df.reset_index(drop=True)
    return df


def write_csv() -> None:
    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    for name in FILES:
        df = read(name)
        df.columns = [c.replace(".", "_") for c in df.columns]
        df.to_csv(out / f"{name}.csv", index=False, float_format="%.17g")


if __name__ == "__main__":
    for n in FILES:
        df = read(n)
        print(f"{n:12s} {df.shape}")
    write_csv()
