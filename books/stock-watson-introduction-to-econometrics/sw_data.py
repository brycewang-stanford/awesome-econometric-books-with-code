"""Load the data of Stock and Watson, *Introduction to Econometrics* (4th ed.).

The authors publish the data and replication programs of the book on
Mark Watson's page at Princeton
(https://www.princeton.edu/~mwatson/Stock-Watson_4E/Stock-Watson-Resources-4e.html).
That site refuses automated downloads, so this module fetches the copy kept
by the Internet Archive of the same file, ``SW_4E_Replication_Data.zip``
(snapshot of June 2023), once, into ``~/.cache/sw4e-data`` (override with
``SW4_CACHE``). You can also download the zip in a browser and unpack it
there, so that ``<cache>/SW_4E_Replication_Data/caschool.dta`` exists.

``read_data("caschool")`` returns a ``.dta`` file with every numeric column
as ``float64`` (Stata evaluates expressions in double precision).
``read_xlsx`` reads the two macroeconomic workbooks with the standard library
(their worksheet properties are rejected by ``openpyxl``).

Run ``python sw_data.py`` once before the Stata do-files: they read the
same cache.
"""

from __future__ import annotations

import io
import os
import time
import urllib.request
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
import pandas as pd

URL = ("https://web.archive.org/web/20230611121202id_/"
       "http://www.princeton.edu/~mwatson/Stock-Watson_4E/SW_4E_Replication_Data.zip")
CACHE = Path(os.environ.get("SW4_CACHE", Path.home() / ".cache" / "sw4e-data"))
DATA = CACHE / "SW_4E_Replication_Data"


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


def fetch(filename: str) -> Path:
    """Path of a data file in the cache, downloading the archive once."""
    path = DATA / filename
    if not path.exists():
        DATA.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(io.BytesIO(_download(URL))) as z:
            for member in z.namelist():
                name = Path(member).name
                if name and not member.startswith("__MACOSX") and not name.startswith("."):
                    (DATA / name).write_bytes(z.read(member))
    if not path.exists():
        raise FileNotFoundError(f"{filename} is not in the Stock-Watson data archive")
    return path


def read_data(name: str) -> pd.DataFrame:
    df = pd.read_stata(fetch(f"{name}.dta"), convert_categoricals=False, convert_dates=False)
    for col in df.columns:
        if pd.api.types.is_numeric_dtype(df[col]) and df[col].dtype != np.float64:
            df[col] = df[col].astype(float)
    return df


_NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def read_xlsx(filename: str) -> pd.DataFrame:
    """The first sheet of ``us_macro_quarterly.xlsx`` / ``us_macro_monthly.xlsx``:
    column ``freq`` (an Excel date) becomes ``date``, the series keep their names."""
    with zipfile.ZipFile(fetch(filename)) as z:
        shared = ["".join(t.text or "" for t in si.iter(_NS + "t"))
                  for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall(_NS + "si")]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    table = []
    for row in sheet.iter(_NS + "row"):
        cells = {}
        for c in row.findall(_NS + "c"):
            v = c.find(_NS + "v")
            if v is None:
                continue
            col = "".join(ch for ch in c.get("r") if ch.isalpha())
            cells[col] = shared[int(v.text)] if c.get("t") == "s" else float(v.text)
        table.append(cells)
    header = table[0]
    out = pd.DataFrame([{header[k]: r.get(k, np.nan) for k in header} for r in table[1:]])
    out.insert(0, "date", pd.to_datetime("1899-12-30") + pd.to_timedelta(out.pop("freq"), unit="D"))
    return out


def stock_returns() -> pd.DataFrame:
    """``Stock_Returns_1931_2002.asc``: year, month, excess return, log dividend yield."""
    return pd.read_csv(fetch("Stock_Returns_1931_2002.asc"), sep=r"\s+", header=None,
                       names=["year", "month", "exreturn", "ln_divyield"])


if __name__ == "__main__":
    print(fetch("caschool.dta").parent, len(list(DATA.glob("*.dta"))), "datasets")
