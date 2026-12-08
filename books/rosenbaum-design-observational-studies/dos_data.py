"""Load the data of Rosenbaum, *Design of Observational Studies* (2nd ed., 2020).

The book's data and R code are in Rosenbaum's R package DOS2 on CRAN
(https://cran.r-project.org/package=DOS2), "Design of Observational Studies,
Companion to the Second Edition". This module downloads the package's
``data/*.rda`` files, version 0.5.2, from the CRAN mirror on GitHub
(https://github.com/cran/DOS2, tag ``0.5.2``) once into ``~/.cache/dos-data``
(override with ``DOS_CACHE``).

``read("NSW")`` returns one data set as a pandas DataFrame (R factors become
pandas categoricals). ``names()`` lists the data sets. ``write_csv()`` writes
a CSV copy of every data set to ``<cache>/csv/<name>.csv`` for the Stata
reference runs in ``stata/`` (factors as their labels, numbers with 17
significant digits).

    python dos_data.py       # downloads everything, writes the CSV copies
"""

from __future__ import annotations

import os
import time
import urllib.request
import warnings
from pathlib import Path

import pandas as pd

MIRROR = "https://raw.githubusercontent.com/cran/"
CACHE = Path(os.environ.get("DOS_CACHE") or Path.home() / ".cache" / "dos-data")

# data set -> (package/version, title of its help page)
DATASETS = {name: ("DOS2/0.5.2", title) for name, title in [
    ("NSW", "National Supported Work randomized experiment"),
    ("angristlavy", "Class size and academic performance: Maimonides' rule"),
    ("antineoplastic", "Biomonitoring of workers exposed to antineoplastic drugs"),
    ("costa", "Welding and DNA-protein crosslinks"),
    ("dynarski", "A natural experiment concerning subsidized college education"),
    ("frontseat", "Safety belts in vehicle crashes"),
    ("hcyst", "Homocysteine and smoking"),
    ("lead", "Lead in children"),
    ("periodontal", "Smoking and periodontal disease"),
    ("pinto", "Welding and DNA-protein crosslinks"),
    ("schoket", "DNA damage in aluminum production workers"),
    ("tannery", "DNA damage among tannery workers"),
    ("teeth", "Smoking and periodontal disease"),
    ("werfel", "Welding fumes and DNA damage"),
]}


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
    p = CACHE / f"{name}.rda"
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(f"{MIRROR}{DATASETS[name][0]}/data/{name}.rda"))
    return p


def fetch_all() -> None:
    for name in DATASETS:
        path(name)


def read(name: str) -> pd.DataFrame:
    """One data set as a DataFrame, as R's ``data(name)`` loads it."""
    import rdata

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")   # "Unknown encoding. Assumed ASCII."
        obj = rdata.read_rda(path(name))[name]
    df = pd.DataFrame(obj)
    df.columns = [str(c) for c in df.columns]
    return df.reset_index(drop=True)


def write_csv() -> Path:
    """CSV copies of all data sets for Stata: ``<cache>/csv/<name>.csv``."""
    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    for name in names():
        df = read(name)
        for c in df.columns:
            if isinstance(df[c].dtype, pd.CategoricalDtype):
                df[c] = df[c].astype(str)
            elif pd.api.types.is_bool_dtype(df[c]):
                df[c] = df[c].astype(float)
        df.to_csv(out / f"{name}.csv", index=False, float_format="%.17g")
    return out


if __name__ == "__main__":
    fetch_all()
    print(f"CSV copies in {write_csv()}")
    for name in names():
        print(f"{name:15s} {read(name).shape}")
    print(f"data in {CACHE}")
