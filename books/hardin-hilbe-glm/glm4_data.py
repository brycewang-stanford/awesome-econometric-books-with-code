"""Load the data of Hardin and Hilbe, *Generalized Linear Models and
Extensions*, 4th edition (Stata Press, 2018).

Stata Press publishes the book's data sets and do-files on the book's
support page, https://www.stata-press.com/data/glmext4.html, as one zip
file, https://www.stata-press.com/data/hh4/glme4.zip (the files of
``net get glme4``). This module downloads that zip once into
``~/.cache/glm4-data`` (override with ``GLM4_CACHE``) and keeps the data
from it. The do-files are in ``original/``.

The do-files also load four of Stata's own example data sets (``sysuse
auto``, ``sysuse cancer``, ``webuse oxygen``, ``webuse ships``). They are
downloaded from Stata Press's copy for Stata 18,
https://www.stata-press.com/data/r18/.

``read("medpar")`` returns a data set as a pandas DataFrame. Stata value
labels are not applied (the columns keep Stata's numeric codes);
``read(name, labels=True)`` applies them. ``read("beta")`` reads
``beta.txt``, the tab-separated file that ``gauss.do`` imports.

``python glm4_data.py`` downloads everything and lists the data sets.
"""

from __future__ import annotations

import io
import os
import time
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd

ZIP_URL = "https://www.stata-press.com/data/hh4/glme4.zip"
STATA_URL = "https://www.stata-press.com/data/r18/"
CACHE = Path(os.environ.get("GLM4_CACHE", Path.home() / ".cache" / "glm4-data"))

# The data sets of glme4.pkg (beta is beta.txt).
BOOK = ["accident", "azdrg112", "beta", "claims", "corrcounts", "doll", "edreligion", "eec",
        "heart", "heart01", "lbw", "medpar", "medpar1", "medparc", "rwm1984", "rwm5panel",
        "tbl19-2", "titanic_altered", "titanicgrp", "warsaw"]
# Stata's example data sets that the do-files load.
STATA = ["auto", "cancer", "oxygen", "ships"]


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


def _file(name: str) -> Path:
    return CACHE / (f"{name}.txt" if name == "beta" else f"{name}.dta")


def fetch_all() -> None:
    """Download the zip file and Stata's example data sets (once)."""
    CACHE.mkdir(parents=True, exist_ok=True)
    if not all(_file(n).exists() for n in BOOK):
        with zipfile.ZipFile(io.BytesIO(_download(ZIP_URL))) as z:
            for info in z.infolist():
                name = Path(info.filename).name
                if not info.is_dir() and name.lower().endswith((".dta", ".txt")):
                    (CACHE / name).write_bytes(z.read(info))
    for n in STATA:
        if not _file(n).exists():
            _file(n).write_bytes(_download(f"{STATA_URL}{n}.dta"))


def names() -> list[str]:
    return BOOK + STATA


def path(name: str) -> Path:
    name = name.removesuffix(".dta").removesuffix(".txt")
    if name not in names():
        raise KeyError(f"{name}: not one of {names()}")
    p = _file(name)
    if not p.exists():
        fetch_all()
    return p


def read(name: str, labels: bool = False) -> pd.DataFrame:
    """A data set as a DataFrame; value labels applied only if ``labels``.

    Stata's byte and int columns come in as int8/int16; they are widened to
    int64, since numpy keeps small types small (``np.log`` of an int8 column
    is float16, good to three digits)."""
    p = path(name)
    if p.suffix == ".txt":
        return pd.read_csv(p, sep="\t")
    df = pd.read_stata(p, convert_categoricals=labels)
    small = [c for c in df.columns if str(df[c].dtype) in ("int8", "int16", "int32")]
    return df.astype({c: "int64" for c in small})


if __name__ == "__main__":
    fetch_all()
    for n in names():
        print(f"{n:16s} {read(n).shape}")
    import hhsim  # the simulated data sets, for the Stata reference runs

    hhsim.write_csv()
    print(f"data in {CACHE}; simulated data sets in {CACHE / 'sim'}")
