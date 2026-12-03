"""Data for Peng Ding, *A First Course in Causal Inference* (2024).

The author publishes the book's R code and data on Harvard Dataverse
(doi:10.7910/DVN/ZX3VEV, version 4.0). ``data(name)`` downloads a file once,
by its Dataverse file id (ids never change), into ``~/.cache/ding-data/raw``
(cache folder overridable with ``DING_CACHE``) and returns it as the book's R code reads it.

A few examples use data sets that ship with R packages; they come from the
CRAN mirrors on GitHub at fixed commits (read with ``pyreadr``) or from the
Rdatasets archive at a fixed commit:

* ``lalonde``: ``Matching::lalonde`` (the 445 men of the NSW experiment);
* ``ZeaMays``: ``HistData::ZeaMays`` (Darwin's pairs of plants);
* ``UCBAdmissions``: ``datasets::UCBAdmissions`` (long format);
* ``erpcp``, ``lead250``: ``sensitivitymw`` / ``sensitivitymv``;
* ``BostonHousing``: ``mlbench::BostonHousing``.

``python dn_data.py`` writes every data set as ``<cache>/<name>.dta`` (numbers
as doubles) for the Stata reference runs. Simulations write their random
draws to ``<cache>/sim`` with ``save_draws`` while a chapter script runs; the
do-files read them, so run a chapter script before its do-file.
"""

from __future__ import annotations

import io
import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

CACHE = Path(os.environ.get("DING_CACHE") or Path.home() / ".cache" / "ding-data")
SIM = CACHE / "sim"

DATAVERSE = "https://dataverse.harvard.edu/api/access/datafile/"
FILES = {  # file name -> Dataverse file id (dataset version 4.0)
    "cps1re74.csv": 7440281, "resume.csv": 7440245, "Penn46_ascii.txt": 7440282,
    "chong.dta": 7440196, "star.dta": 7440219, "nhanes_bmi.csv": 7440222,
    "mlda.csv": 7440250, "house.csv": 7440262, "jobsdata.csv": 7440269,
    "card1995.csv": 7440266, "indianroad.csv": 7440207, "italy.csv": 7440249,
    "mr_bmisbp.csv": 7440264, "NCHS2003.txt": 7440258,
}
CRAN = "https://raw.githubusercontent.com/cran/"
RDA = {
    "lalonde": CRAN + "Matching/1208eaa7bfa888b1fc903481dddfb8c0dffa40d5/data/lalonde.rda",
    "erpcp": CRAN + "sensitivitymw/c29739154c3e7b29b80818f2bef67ba40a3816d9/data/erpcp.rda",
    "lead250": CRAN + "sensitivitymv/fa8bede6f3754895cfcebd7b4871c00e6c7c4a5f/data/lead250.rda",
    "BostonHousing": CRAN + "mlbench/cac29006212630e1779cebbe25818dc558e0c04c/data/BostonHousing.rda",
}
RDATASETS = ("https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/"
             "1dcc2bf5f955cc1224a3e1307256e1fe86b68dae/csv/")
RCSV = {"ZeaMays": RDATASETS + "HistData/ZeaMays.csv",
        "UCBAdmissions": RDATASETS + "datasets/UCBAdmissions.csv"}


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


def path(fname: str) -> Path:
    """Local path of a downloaded file (downloaded on first use)."""
    p = CACHE / "raw" / fname
    if not p.exists():
        p.parent.mkdir(parents=True, exist_ok=True)
        if fname in FILES:
            url = DATAVERSE + str(FILES[fname])
        else:
            stem = fname.rsplit(".", 1)[0]
            url = RDA.get(stem) or RCSV[stem]
        tmp = p.with_suffix(p.suffix + ".part")
        tmp.write_bytes(_download(url))
        tmp.rename(p)
    return p


def data(name: str) -> pd.DataFrame:
    """The data set ``name`` as the book's R code reads it."""
    if name in RDA:
        import pyreadr
        res = pyreadr.read_r(str(path(name + ".rda")))
        df = next(iter(res.values())).reset_index(drop=True)
        if name in ("erpcp", "lead250"):       # matched pairs: treated, control
            df.columns = ["treated", "control"]
        return df
    if name in RCSV:
        return pd.read_csv(path(name + ".csv")).drop(columns=["rownames"], errors="ignore")
    if name == "cps1re74":                      # read.table(header = TRUE)
        return pd.read_csv(path("cps1re74.csv"), sep=r"\s+")
    if name == "Penn46":                        # read.table(): whitespace, header row
        return pd.read_csv(path("Penn46_ascii.txt"), sep=r"\s+")
    if name == "NCHS2003":
        return pd.read_csv(path("NCHS2003.txt"), sep="\t")
    if name in ("chong", "star"):
        return pd.read_stata(path(name + ".dta"), convert_categoricals=True)
    df = pd.read_csv(path(name + ".csv"))
    if name in ("nhanes_bmi", "house"):        # read.csv(...)[, -1]
        df = df.iloc[:, 1:]
    return df


def save_draws(name: str, *arrays) -> None:
    """Write random draws for the Stata run: raw little-endian float64, C order."""
    SIM.mkdir(parents=True, exist_ok=True)
    with open(SIM / f"{name}.bin", "wb") as fh:
        for a in arrays:
            np.ascontiguousarray(a, dtype="<f8").tofile(fh)


def save_csv(name: str, df: pd.DataFrame) -> Path:
    """Write a frame of draws (or derived data) for Stata as CSV with full precision."""
    SIM.mkdir(parents=True, exist_ok=True)
    p = SIM / f"{name}.csv"
    df.to_csv(p, index=False, float_format="%.17g")
    return p


NAMES = ["cps1re74", "resume", "Penn46", "chong", "star", "nhanes_bmi", "mlda", "house",
         "jobsdata", "card1995", "indianroad", "italy", "mr_bmisbp", "NCHS2003",
         "lalonde", "erpcp", "lead250", "BostonHousing", "ZeaMays", "UCBAdmissions"]


def to_stata(name: str) -> Path:
    df = data(name).copy()
    for c in df.columns:
        if isinstance(df[c].dtype, pd.CategoricalDtype):
            df[c] = df[c].astype(str)
        elif pd.api.types.is_bool_dtype(df[c]) or pd.api.types.is_numeric_dtype(df[c]):
            df[c] = df[c].astype("float64")
    df.columns = [c.replace(".", "_") for c in df.columns]
    out = CACHE / f"{name}.dta"
    df.to_stata(out, write_index=False, version=118)
    return out


if __name__ == "__main__":
    for name in NAMES:
        print(to_stata(name))


def boot_index(name: str, B: int, n: int, seed: int) -> np.ndarray:
    """B bootstrap resamples of 0..n-1 (one per row), saved for the Stata run."""
    idx = np.random.default_rng(seed).integers(0, n, size=(B, n))
    save_draws(name, idx)
    return idx
