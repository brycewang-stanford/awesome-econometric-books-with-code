"""Data of Barrett, D'Agostino McGowan and Gerke, *Causal Inference in R*.

The book reads its data from R packages. This helper downloads the
packages' ``.rda`` files from fixed commits of their GitHub repositories,
reads them with ``pyreadr`` and writes one CSV per data set into
``~/.cache/cir-data`` (or ``$CIR_CACHE``). The chapter scripts and the
Stata do-files read the same CSV files.

    python cir_data.py          # downloads everything once

Columns are written as R stores them, except two types that need a choice:

* ``hms`` times (``park_close``, ``park_open``, ...) become seconds after
  midnight, which is what R's ``model.matrix`` uses in the book's models;
* dates become ``YYYY-MM-DD`` strings.
"""

from __future__ import annotations

import os
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

CACHE = Path(os.environ.get("CIR_CACHE") or Path.home() / ".cache" / "cir-data")

SOURCES = {
    # name: (repository, commit, file)
    "net_data": ("r-causal/causalworkshop", "dd936d6c76b211053ceca8b6f766b32ffad80677", "data/net_data.rda"),
    "seven_dwarfs_train": ("LucyMcGowan/touringplans", "095ab66d391de7a13b5259259983f19eb14a2932",
                           "data/seven_dwarfs_train.rda"),
    "seven_dwarfs_train_2018": ("LucyMcGowan/touringplans", "095ab66d391de7a13b5259259983f19eb14a2932",
                                "data/seven_dwarfs_train_2018.rda"),
    "parks_metadata_raw": ("LucyMcGowan/touringplans", "095ab66d391de7a13b5259259983f19eb14a2932",
                           "data/parks_metadata_raw.rda"),
    "datasaurus_dozen": ("jumpingrivers/datasauRus", "269706b98d171fe52258e4a7288e26e1b37512f5",
                         "data/datasaurus_dozen.rda"),
    "causal_quartet": ("r-causal/quartets", "78e1cfb47db26dbbd23760d43028da2e7fae0b9c", "data/causal_quartet.rda"),
    "causal_quartet_time": ("r-causal/quartets", "78e1cfb47db26dbbd23760d43028da2e7fae0b9c",
                            "data/causal_quartet_time.rda"),
}


def _fetch(name: str) -> Path:
    repo, sha, path = SOURCES[name]
    raw = CACHE / "rda" / f"{name}.rda"
    if not raw.exists():
        raw.parent.mkdir(parents=True, exist_ok=True)
        url = f"https://raw.githubusercontent.com/{repo}/{sha}/{path}"
        with urllib.request.urlopen(url) as r:
            raw.write_bytes(r.read())
    return raw


def _clean(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    for c in df.columns:
        s = df[c]
        if pd.api.types.is_timedelta64_dtype(s):
            df[c] = s.dt.total_seconds()
        elif pd.api.types.is_datetime64_any_dtype(s):
            if (s.dropna().dt.normalize() == s.dropna()).all():
                df[c] = s.dt.strftime("%Y-%m-%d")
        elif isinstance(s.dtype, pd.CategoricalDtype):
            df[c] = s.astype(str).where(s.notna())
    return df


def csv_path(name: str) -> Path:
    out = CACHE / f"{name}.csv"
    if not out.exists():
        import pyreadr

        res = pyreadr.read_r(str(_fetch(name)))
        df = _clean(next(iter(res.values())))
        out.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(out, index=False, float_format="%.17g")
    return out


def load(name: str) -> pd.DataFrame:
    return pd.read_csv(csv_path(name))


def sim_path(name: str) -> Path:
    """Where a chapter script writes the random draws that Stata reads."""
    p = CACHE / "sim" / f"{name}.csv"
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


if __name__ == "__main__":
    for n in SOURCES:
        print(n, csv_path(n))
