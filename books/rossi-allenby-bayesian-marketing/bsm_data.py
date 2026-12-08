"""Load the data of Rossi, Allenby and McCulloch, *Bayesian Statistics and
Marketing* (Wiley, 2005).

The book's data sets ship with the authors' R package bayesm (CRAN). This
module downloads the package's ``data/`` files at a fixed release (``VERSION``
below) from the CRAN mirror on GitHub, https://github.com/cran/bayesm, once
into ``~/.cache/bsm-data`` (override with ``BSM_CACHE``), and reads them with
the ``rdata`` package; R is not needed.

``read(name)`` returns what R's ``data(name)`` gives, in pandas form:

- ``Scotch``, ``cheese``, ``customerSat``, ``tuna``: a DataFrame;
- ``bank``, ``detailing``, ``margarine``, ``orangeJuice``: R lists of two data
  frames, returned as a dict of DataFrames (e.g. ``read("margarine")
  ["choicePrice"]`` and ``["demos"]``);
- ``camera``: a list of 332 respondents, returned as a list of dicts with
  ``y`` (choices, numpy array) and ``X`` (design matrix, DataFrame).

R factors become pandas categoricals. ``python bsm_data.py`` downloads
everything and lists the data sets.
"""

from __future__ import annotations

import os
import time
import urllib.request
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

PACKAGE = "bayesm"
VERSION = "3.1-7"          # CRAN release of 2025-11-11
BASE = f"https://raw.githubusercontent.com/cran/{PACKAGE}/{VERSION}/data/"
CACHE = Path(os.environ.get("BSM_CACHE", Path.home() / ".cache" / "bsm-data"))

FILES = {
    "Scotch": "Scotch.rda", "bank": "bank.rda", "camera": "camera.RData",
    "cheese": "cheese.rda", "customerSat": "customerSat.rda", "detailing": "detailing.rda",
    "margarine": "margarine.rda", "orangeJuice": "orangeJuice.rda", "tuna": "tuna.rda",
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
    p = CACHE / FILES[name]
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(BASE + FILES[name]))
    return p


def fetch_all() -> None:
    for name in FILES:
        path(name)


def _clean(obj):
    """rdata's objects -> plain pandas / numpy (string column names, no xarray)."""
    if isinstance(obj, pd.DataFrame):
        obj = obj.copy()
        obj.columns = [str(c) for c in obj.columns]
        return obj.reset_index(drop=True)
    if isinstance(obj, dict):
        return {str(k): _clean(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_clean(v) for v in obj]
    if hasattr(obj, "to_pandas") and getattr(obj, "ndim", 0) == 2:   # xarray matrix
        d = obj.to_pandas()
        d.columns = [str(c) for c in d.columns]
        return d.reset_index(drop=True)
    if hasattr(obj, "values") and not isinstance(obj, np.ndarray):
        return np.asarray(obj.values)
    return obj


def read(name: str):
    """A data set as ``data(name)`` gives it in R (see the module docstring)."""
    import rdata
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")     # "Unknown encoding. Assumed ASCII."
        obj = rdata.read_rda(path(name))
    return _clean(obj[name])


def _shape(obj) -> str:
    if isinstance(obj, pd.DataFrame):
        return str(obj.shape)
    if isinstance(obj, dict):
        return "{" + ", ".join(f"{k}: {_shape(v)}" for k, v in obj.items()) + "}"
    if isinstance(obj, list):
        return f"list of {len(obj)}, first {_shape(obj[0])}"
    return str(getattr(obj, "shape", type(obj).__name__))


def _stata_names(d: pd.DataFrame) -> pd.DataFrame:
    """Column names Stata accepts: dots become underscores (``Fs5.`` -> ``Fs5_``)."""
    d = d.copy()
    d.columns = [c.replace(".", "_") for c in d.columns]
    return d


def write_csv() -> Path:
    """CSV copies of the tables for the Stata reference runs, in ``<cache>/csv``.

    Numbers are written with 17 significant digits, so Stata reads the values
    Python reads; R factors are written as their labels; dots in column names
    become underscores.
    """
    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    tables = {}
    for name in FILES:
        if name == "camera":
            continue
        obj = read(name)
        if isinstance(obj, dict):
            for k, v in obj.items():
                tables[f"{name}_{k}"] = v
        else:
            tables[name] = obj
    for key, d in tables.items():
        _stata_names(d).to_csv(out / f"{key}.csv", index=False, float_format="%.17g")
    return out


if __name__ == "__main__":
    fetch_all()
    print(f"CSV copies for Stata in {write_csv()}")
    for n in names():
        print(f"{n:12s} {_shape(read(n))}")
    print(f"data in {CACHE}")
