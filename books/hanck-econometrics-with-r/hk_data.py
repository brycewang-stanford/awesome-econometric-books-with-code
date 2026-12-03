"""Load the data of Hanck, Arnold, Gerber and Schmelzer, *Introduction to Econometrics with R*.

The book loads most of its data from the R package AER (``data(CASchools)``)
and a few files from the ``data/`` folder of its own repository
(https://github.com/mca91/EconometricsWithR). R is not needed here:

* the AER data sets come from the CSV mirror of R's data sets,
  https://github.com/vincentarelbundock/Rdatasets, at a fixed commit (the
  values agree with ``data()`` in R to 1e-13);
* the book's own files come from its repository at a fixed commit.

Every file is downloaded once into ``~/.cache/hanck-data`` (override with
``HANCK_CACHE``). ``python hk_data.py`` downloads all of them; run it once
before the Stata do-files, which read the same cache.

``aer("CASchools")`` returns an AER data set as R has it (R's row names are
dropped, except for the two time series, whose dates are kept in ``date``);
``book("cps_ch3.xlsx")`` returns one of the book's files. Every numeric column
is ``float64``, as Stata evaluates expressions in double precision.
"""

from __future__ import annotations

import io
import os
import re
import time
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

RDATASETS = "1dcc2bf5f955cc1224a3e1307256e1fe86b68dae"
BOOK = "ea7272a54b57f96a298b8075608c83bc21c6f47c"
AER_URL = f"https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/{RDATASETS}/csv/AER/"
BOOK_URL = f"https://raw.githubusercontent.com/mca91/EconometricsWithR/{BOOK}/data/"
CACHE = Path(os.environ.get("HANCK_CACHE") or Path.home() / ".cache" / "hanck-data")

AER = ["CASchools", "CPSSWEducation", "CigarettesSW", "FrozenJuice", "Journals",
       "MASchools", "NYSESW", "Fatalities", "HMDA", "STAR"]
FILES = ["cps_ch3.xlsx", "us_macro_quarterly.xlsx", "Stock_Returns_1931_2002.xlsx",
         "Wilshire5000.csv"]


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


def fetch(filename: str) -> Path:
    """Path of a data file in the cache, downloading it once."""
    path = CACHE / filename
    if not path.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        url = (AER_URL + filename) if filename[:-4] in AER else (BOOK_URL + filename)
        tmp = path.with_suffix(path.suffix + ".part")
        tmp.write_bytes(_download(url))
        tmp.replace(path)
    return path


def _float(df: pd.DataFrame) -> pd.DataFrame:
    for col in df.columns:
        if pd.api.types.is_numeric_dtype(df[col]) and not pd.api.types.is_bool_dtype(df[col]) \
                and df[col].dtype != np.float64:
            df[col] = df[col].astype(float)
    return df


def aer(name: str) -> pd.DataFrame:
    """An AER data set, as ``data(name)`` gives it in R."""
    df = pd.read_csv(fetch(name + ".csv"))
    first = df.columns[0]
    if name == "NYSESW":
        df = df.rename(columns={first: "date"})
    else:
        df = df.drop(columns=first)
    return _float(df)


def book(filename: str, **kwargs) -> pd.DataFrame:
    """One of the files in the book's ``data/`` folder."""
    path = fetch(filename)
    if path.suffix == ".csv":
        df = pd.read_csv(path, **kwargs)
    else:
        df = pd.read_excel(_clean_xlsx(path), **kwargs)
    return _float(df)


def _clean_xlsx(path: Path) -> io.BytesIO:
    """The workbook without the sheet attributes ``synchVertical`` and
    ``synchHorizontal``, which ``cps_ch3.xlsx`` carries and openpyxl rejects."""
    src = zipfile.ZipFile(path)
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as out:
        for item in src.infolist():
            data = src.read(item.filename)
            if item.filename.startswith("xl/worksheets/"):
                data = re.sub(rb' synch(Vertical|Horizontal)="[^"]*"', b"", data)
            out.writestr(item, data)
    buf.seek(0)
    return buf


if __name__ == "__main__":
    for n in AER:
        fetch(n + ".csv")
    for f in FILES:
        fetch(f)
    print(CACHE, len(AER) + len(FILES), "files")
