"""Load the data of Shumway and Stoffer, *Time Series Analysis and Its
Applications: With R Examples* (5th ed., 2025).

The data sets are those of the authors' R package astsa. Its source tarball
(``astsa_2.5.11.tar.gz``) is committed in the authors' repository
https://github.com/nickpoison/astsa; this module downloads it from a fixed
commit once into ``~/.cache/shumway-stoffer-data`` (override with
``SS_CACHE``), unpacks ``data/*.rda`` and reads them with ``pyreadr``, so
neither R nor Stata is needed.

``pyreadr`` returns the values of an R time series but drops its ``tsp``
attribute (start, end, frequency). ``TSP`` below restores it; it was read once
from the same files with R (``tsp(x)``). ``series(name)`` returns a
``pandas.Series`` with the R time ``time(x)`` as index;
``frame(name)`` returns the columns of a multivariate series.

``to_csv(name)`` writes a series (or several) to ``<cache>/csv/<name>.csv``
with the columns ``t`` (1, 2, ...), ``time`` (R's time) and the values, for
the do-files in ``stata/``. Simulated series: Stata and NumPy draw
different random numbers, so the chapter scripts draw with NumPy and write
the draws to ``<cache>/sim/``; the do-files read them there. Run a chapter
script before its do-file.
"""

from __future__ import annotations

import os
import tarfile
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

COMMIT = "f2e8e2725f5e23313d48c68ae8ac337599b6b734"
URL = f"https://raw.githubusercontent.com/nickpoison/astsa/{COMMIT}/astsa_2.5.11.tar.gz"
CACHE = Path(os.environ.get("SS_CACHE", Path.home() / ".cache" / "shumway-stoffer-data"))
SIM = CACHE / "sim"
CSV = CACHE / "csv"

# tsp(x) in R: start, frequency (the end follows from the length).
TSP = {
    "cardox": (1958 + 2 / 12, 12), "chicken": (2001 + 7 / 12, 12), "cmort": (1970, 52),
    "tempr": (1970, 52), "part": (1970, 52), "lap": (1970, 52), "so2": (1970, 52),
    "ENSO": (1951, 12), "EQ5": (1, 1), "EXP6": (1, 1), "flu": (1968, 12), "GDP": (1947, 4),
    "GNP": (1947, 4), "gnp": (1947, 4), "gtemp_both": (1850, 1), "gtemp_land": (1850, 1),
    "gtemp_ocean": (1850, 1), "Hare": (1845, 1), "Lynx": (1845, 1), "hor": (1982, 4),
    "jj": (1960, 4), "MEI": (1950, 12), "qinfl": (1953, 4), "qintr": (1953, 4),
    "rec": (1950, 12), "soi": (1950, 12), "salmon": (2003 + 8 / 12, 12), "speech": (1, 1),
    "star": (1, 1), "varve": (1, 1), "USpop": (1900, 0.1), "USpop20": (1900, 0.1),
    "blood": (1, 1), "WBC": (1, 1), "PLT": (1, 1), "HCT": (1, 1), "unemp": (1948, 12),
    "prodn": (1948, 12), "birth": (1948, 12), "sunspotz": (1749, 2), "polio": (1970, 12),
    "econ5": (1948.5, 4), "UnempRate": (1948, 12), "oil": (2000, 52), "gas": (2000, 52),
}
# Objects that live in a file of another name.
FILE = {"GNP": "GNP23", "GDP": "GDP23"}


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


def fetch() -> Path:
    """The folder of astsa's ``.rda`` files in the cache (downloaded once)."""
    data = CACHE / "data"
    if not (data / "soi.rda").exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        tgz = CACHE / "astsa_2.5.11.tar.gz"
        if not tgz.exists():
            tgz.write_bytes(_download(URL))
        data.mkdir(exist_ok=True)
        with tarfile.open(tgz) as tar:
            for m in tar.getmembers():
                if m.name.startswith("astsa/data/") and m.name.endswith(".rda"):
                    m.name = Path(m.name).name
                    tar.extract(m, data)
    return data


def _read(name: str) -> pd.DataFrame:
    import pyreadr

    path = fetch() / f"{FILE.get(name, name)}.rda"
    return pyreadr.read_r(str(path))[name]


def _time(name: str, n: int) -> np.ndarray:
    start, freq = TSP.get(name, (1, 1))
    return start + np.arange(n) / freq


def series(name: str, column: str | None = None) -> pd.Series:
    """An astsa series with R's ``time(x)`` as index (a column of an mts with ``column``)."""
    d = _read(name)
    col = column if column is not None else d.columns[0]
    s = pd.Series(d[col].to_numpy(float), index=_time(name, len(d)), name=column or name)
    return s


def frame(name: str) -> pd.DataFrame:
    """A multivariate astsa series (or data frame) with R's time as index."""
    d = _read(name)
    d.index = _time(name, len(d))
    return d.astype(float)


def sim_path(name: str) -> Path:
    SIM.mkdir(parents=True, exist_ok=True)
    return SIM / f"{name}.csv"


def to_csv(name: str, data: pd.DataFrame | pd.Series) -> Path:
    """Write ``data`` (index = R time) to ``<cache>/csv/<name>.csv`` with columns t, time, values."""
    CSV.mkdir(parents=True, exist_ok=True)
    d = data.to_frame() if isinstance(data, pd.Series) else data.copy()
    out = pd.DataFrame({"t": np.arange(1, len(d) + 1), "time": np.asarray(d.index, float)})
    for c in d.columns:
        out[c] = d[c].to_numpy(float)
    path = CSV / f"{name}.csv"
    out.to_csv(path, index=False, float_format="%.17g")
    return path


def export_all() -> None:
    """Write every series the do-files read to ``<cache>/csv/`` (run once)."""
    to_csv("soirec", pd.DataFrame({"soi": series("soi"), "rec": series("rec")}))
    to_csv("chicken", series("chicken"))
    lap = frame("lap")
    to_csv("mort", pd.DataFrame({"cmort": series("cmort"), "tempr": series("tempr"),
                                 "part": series("part"), "co": lap["co"]}))
    to_csv("lynx", pd.DataFrame({"Lynx": series("Lynx"), "Hare": series("Hare")}))
    for name in ("gtemp_land", "ENSO", "varve", "cardox", "star", "GNP", "flu", "hor", "EQ5", "EXP6"):
        to_csv(name, series(name))
    djia = _read("djia")
    to_csv("djia", pd.Series(djia["Close"].to_numpy(float), index=np.arange(1, len(djia) + 1.0), name="close"))


if __name__ == "__main__":
    print(fetch())
    export_all()
    print(CSV)
