"""Load the data of Train, *Discrete Choice Methods with Simulation* (2nd ed.,
Cambridge University Press, 2009).

Two sources:

- ``vehicle``: the stated-preference vehicle-choice data that ship with Train's
  own Matlab code for the book's mixed logit, estimated by maximum simulated
  likelihood (Chapters 6 and 10, ``train_mxlmsl_06.zip``) and by hierarchical
  Bayes (Chapter 12, ``train_mxlhb_06.zip``), both at
  https://eml.berkeley.edu/Software/abstracts/train1006mxlmsl.html. The two
  archives carry the same ``data.txt``.
- ``Heating``, ``HC``, ``Electricity``, ``Mode``: the data of Train's four
  exercises for the book (multinomial logit, nested logit, mixed logit,
  multinomial probit), as published with Yves Croissant in the R package
  mlogit, release 2.0-0, from the CRAN mirror https://github.com/cran/mlogit.

Files are downloaded once into ``~/.cache/dcm-data`` (override with
``DCM_CACHE``). ``read(name)`` returns a pandas DataFrame:

- ``vehicle``: ``XMAT`` of Train's code, one row per alternative per choice
  situation (4,452 rows): person, choice situation, chosen (1/0), then the
  attributes listed in ``VEHICLE_COLUMNS`` (named after the comments in
  ``mxlmsl.m``). ``read("vehicle_hb")`` reads the identical copy in the
  hierarchical-Bayes archive;
- the mlogit data sets: the data frames of ``data(Heating)`` etc. in R (wide
  format, as the exercises start from), read with the ``rdata`` package.

``python dcm_data.py`` downloads everything, lists the data sets and writes
CSV copies into ``<cache>/csv`` for the Stata reference runs (``write_csv``;
dots in the mlogit column names become underscores, ``ic.gc`` -> ``ic_gc``,
and factors are written as their labels).
"""

from __future__ import annotations

import io
import os
import time
import urllib.request
import warnings
import zipfile
from pathlib import Path

import pandas as pd

TRAIN = "https://eml.berkeley.edu/Software/source_code/"
ZIPS = {"msl": "train_mxlmsl_06.zip", "hb": "train_mxlhb_06.zip"}
MLOGIT = "https://raw.githubusercontent.com/cran/mlogit/2.0-0/data/"
MLOGIT_DATA = ["Heating", "HC", "Electricity", "Mode"]
CACHE = Path(os.environ.get("DCM_CACHE", Path.home() / ".cache" / "dcm-data"))

# Columns of data.txt, from the comments in mxlmsl.m
VEHICLE_COLUMNS = [
    "person", "situation", "chosen",
    "neg_price",        # negative of price, tens of thousands of dollars
    "neg_opcost",       # negative of operating cost, dollars per month
    "range",            # range in hundreds of miles (0 if not electric)
    "electric", "gas", "hybrid",           # 1/0
    "high_perf", "med_hi_perf",            # high performance; medium or high (1/0)
]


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
    return ["vehicle"] + MLOGIT_DATA


def path(name: str) -> Path:
    if name == "vehicle":
        p = CACHE / "mxlmsl" / "data.txt"
        if not p.exists():
            p.parent.mkdir(parents=True, exist_ok=True)
            with zipfile.ZipFile(io.BytesIO(_download(TRAIN + ZIPS["msl"]))) as z:
                p.write_bytes(z.read("data.txt"))
        return p
    if name in ("vehicle_hb",):
        p = CACHE / "mxlhb" / "data.txt"
        if not p.exists():
            p.parent.mkdir(parents=True, exist_ok=True)
            with zipfile.ZipFile(io.BytesIO(_download(TRAIN + ZIPS["hb"]))) as z:
                p.write_bytes(z.read("data.txt"))
        return p
    if name not in MLOGIT_DATA:
        raise KeyError(f"{name!r}: not a data set; see names()")
    p = CACHE / "mlogit" / f"{name}.rda"
    if not p.exists():
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(MLOGIT + f"{name}.rda"))
    return p


def fetch_all() -> None:
    for name in names() + ["vehicle_hb"]:
        path(name)


def read(name: str) -> pd.DataFrame:
    if name in ("vehicle", "vehicle_hb"):
        d = pd.read_csv(path(name), sep=r"\s+", header=None)
        if d.shape[1] == len(VEHICLE_COLUMNS):
            d.columns = VEHICLE_COLUMNS
        return d
    import rdata
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        d = rdata.read_rda(path(name))[name]
    d.columns = [str(c) for c in d.columns]
    return d.reset_index(drop=True)


def write_csv() -> Path:
    """Write every data set as ``<cache>/csv/<name>.csv`` for Stata."""
    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    for name in names():
        d = read(name).copy()
        d.columns = [c.replace(".", "_") for c in d.columns]
        for c in d.columns:
            if isinstance(d[c].dtype, pd.CategoricalDtype):
                d[c] = d[c].astype(str)
        d.to_csv(out / f"{name}.csv", index=False, float_format="%.17g")
    return out


if __name__ == "__main__":
    fetch_all()
    write_csv()
    assert path("vehicle").read_bytes() == path("vehicle_hb").read_bytes()
    for n in names():
        print(f"{n:12s} {read(n).shape}")
    print(f"data in {CACHE}")
