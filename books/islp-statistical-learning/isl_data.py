"""Data for James, Witten, Hastie, Tibshirani and Taylor, *An Introduction to
Statistical Learning with Applications in Python* (ISLP, 2023).

The book's labs load their data with ``ISLP.load_data(name)``. ``data(name)``
returns the same frame without installing the ISLP package: it downloads the
CSV from the ISLP repository at a fixed commit into a cache and applies the
same conversions as ``load_data`` (unordered and ordered categoricals, the
month and hour order of ``Bikeshare``, ``Auto`` indexed by ``name``, the four
parts of ``Khan`` with genes renamed ``G0001``, ...). ``USArrests``, which the
Chapter 12 lab gets from R through ``statsmodels``' ``get_rdataset``, comes
from a fixed commit of the Rdatasets archive.

The Stata reference runs read the very same frames: ``python isl_data.py``
writes every data set the labs use to ``~/.cache/islp-data/<name>.dta``
(override with ``ISLP_CACHE``), numeric columns as doubles and categoricals as
labelled integers coded in the category order of pandas (so ``i.var`` in
Stata drops the same first level as the book's ``ModelSpec``). Splits, folds
and bootstrap draws that the labs make with NumPy or scikit-learn are written
by the chapter scripts with ``save_csv`` to ``<cache>/draws``; the do-files
read them.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

CACHE = Path(os.environ.get("ISLP_CACHE") or Path.home() / ".cache" / "islp-data")
DRAWS = CACHE / "draws"
COMMIT = "46fb7dfaa39a41c007c627cc6a90dba3a88e5b2c"
BASE = f"https://raw.githubusercontent.com/intro-stat-learning/ISLP/{COMMIT}/ISLP/data/"

UNORDERED = {
    "Hitters": ["League", "Division", "NewLeague"],
    "Caravan": ["Purchase"],
    "Carseats": ["ShelveLoc", "Urban", "US"],
    "College": ["Private"],
    "Publication": ["mech"],
    "BrainCancer": ["sex", "diagnosis", "loc", "stereo"],
    "Wage": ["maritl", "race", "region", "jobclass", "health", "health_ins"],
    "Default": ["default", "student"],
    "Credit": ["Gender", "Student", "Married", "Ethnicity"],
    "OJ": ["Purchase", "Store7"],
    "Smarket": ["Direction"],
    "Weekly": ["Direction"],
}
ORDERED = {"Wage": ["education"]}
INDEX = {"Auto": "name"}
RDATASETS = ("https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/"
             "1dcc2bf5f955cc1224a3e1307256e1fe86b68dae/csv/")
EXTERNAL = {"USArrests": RDATASETS + "datasets/USArrests.csv"}
MONTHS = ["Jan", "Feb", "March", "April", "May", "June", "July", "Aug", "Sept",
          "Oct", "Nov", "Dec"]

USED = ["Boston", "Carseats", "Smarket", "Caravan", "Bikeshare", "Auto", "Portfolio",
        "Hitters", "Wage", "BrainCancer", "Publication", "Fund", "Default", "NYSE", "USArrests"]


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


def _csv(file: str, url: str | None = None) -> pd.DataFrame:
    path = CACHE / file
    if not path.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        path.write_bytes(_download(url or BASE + file))
    return pd.read_csv(path)


def data(name: str):
    """The data set ``name`` as ``ISLP.load_data(name)`` returns it."""
    if name == "Khan":
        out = {}
        for part in ("xtest", "xtrain"):
            x = _csv(f"Khan_{part}.csv")
            out[part] = x.rename(columns={f"V{d}": f"G{d:04d}" for d in range(1, x.shape[1] + 1)})
        for part in ("ytest", "ytrain"):
            out[part] = _csv(f"Khan_{part}.csv").rename(columns={"x": "Y"})["Y"]
        return {k: out[k] for k in ("xtest", "xtrain", "ytest", "ytrain")}
    if name in EXTERNAL:
        return _csv(f"{name}.csv", EXTERNAL[name]).set_index("rownames").rename_axis(None)
    df = _csv(f"{name}.csv")
    if name == "Bikeshare":
        df["weathersit"] = pd.Categorical(df["weathersit"], ordered=False)
        df["mnth"] = pd.Categorical(df["mnth"], ordered=False, categories=MONTHS)
        df["hr"] = pd.Categorical(df["hr"], ordered=False, categories=range(24))
        return df
    if name == "NYSE":
        df["day_of_week"] = pd.Categorical(df["day_of_week"], ordered=False,
                                           categories=["mon", "tues", "wed", "thur", "fri"])
        return df.set_index("date")
    for col in UNORDERED.get(name, []):
        df[col] = pd.Categorical(df[col])
    for col in ORDERED.get(name, []):
        df[col] = pd.Categorical(df[col], ordered=True)
    if name in INDEX:
        df = df.set_index(INDEX[name])
    return df


def save_csv(name: str, frame) -> Path:
    """Write splits, folds or bootstrap draws for the Stata run."""
    DRAWS.mkdir(parents=True, exist_ok=True)
    path = DRAWS / f"{name}.csv"
    pd.DataFrame(frame).to_csv(path, index=False)
    return path


def to_stata(name: str) -> Path:
    df = data(name).reset_index(drop=name in ("NYSE", "USArrests"))
    out = pd.DataFrame(index=df.index)
    for c in df.columns:
        s = df[c]
        if isinstance(s.dtype, pd.CategoricalDtype):
            # labelled integers 1, 2, ... in the category order of pandas
            out[c] = (s.cat.codes + 1).astype("float64").where(s.notna())
            out[c + "_lab"] = s.astype(str).where(s.notna(), "")
        elif pd.api.types.is_bool_dtype(s) or pd.api.types.is_numeric_dtype(s):
            out[c] = s.astype("float64")
        else:
            out[c] = s.astype(str)
    path = CACHE / f"{name}.dta"
    out.to_stata(path, write_index=False, version=118)
    return path


if __name__ == "__main__":
    CACHE.mkdir(parents=True, exist_ok=True)
    for name in USED:
        print(to_stata(name))
    data("Khan")
