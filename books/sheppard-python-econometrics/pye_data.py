"""Load the data of Sheppard, *Introduction to Python for Econometrics,
Statistics and Data Analysis*, 5th edition (2021).

The notes' page (https://www.kevinsheppard.com/teaching/python/notes/) has the
data of the worked examples of Chapter 31 as two zip files (the FTSE 100 index
and the Fama-French portfolios) and the code and data of every chapter as
``code_from_notes.zip``, which holds the two Excel files of Chapter 16's
examples (US state GDP growth and the NSW training experiment). Chapter 21
uses three data sets that ship with statsmodels (``statecrime``, ``star98``
and ``sunspots``); they are read here from the statsmodels repository at the
v0.14.4 tag, so that they do not depend on the installed statsmodels.

The module downloads everything once into ``~/.cache/sheppard-data``
(override with ``SHEPPARD_CACHE``). ``read(name)`` returns a DataFrame:

* ``"ftse"``: FTSE 100 daily prices, 1984-2012, oldest first, indexed by date;
* ``"famafrench"``: monthly Fama-French factors and the 25 size/value
  portfolios, 1926-2011;
* ``"state_gdp"``: GDP and GDP growth of the US states, 2009-2012;
* ``"nsw"``: the NSW training experiment (Chapter 16's example);
* ``"statecrime"``, ``"star98"``, ``"sunspots"``: as
  ``statsmodels.datasets.<name>.load_pandas().data`` returns them.

Chapters 19 and 22 use random numbers. ``draws_ch19()`` and ``draws_ch22()``
make them with NumPy's ``default_rng`` and a fixed seed, so that every run of
the chapter scripts uses the same numbers.

The do-files read the same data as CSV: ``python pye_data.py`` writes
``<cache>/csv/<name>.csv`` (17 significant digits, so Stata reads exactly the
numbers Python reads), including the random draws. Run it once before the
do-files.
"""

from __future__ import annotations

import io
import os
import time
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

NOTES = "https://www.kevinsheppard.com/files/teaching/python/notes/"
STATSMODELS = "https://raw.githubusercontent.com/statsmodels/statsmodels/v0.14.4/statsmodels/datasets/"
CACHE = Path(os.environ.get("SHEPPARD_CACHE") or Path.home() / ".cache" / "sheppard-data")
RAW = CACHE / "raw"
CSV = CACHE / "csv"

# file in the cache -> (url, member of the zip file or None)
FILES = {
    "FTSE_1984_2012.csv": (NOTES + "FTSE_1984_2012.zip", "FTSE_1984_2012.csv"),
    "FamaFrench.csv": (NOTES + "FamaFrench.zip", "FamaFrench.csv"),
    "NSW.xls": (NOTES + "code_from_notes.zip", "NSW.xls"),
    "US_state_GDP.xls": (NOTES + "code_from_notes.zip", "US_state_GDP.xls"),
    "statecrime.csv": (STATSMODELS + "statecrime/statecrime.csv", None),
    "star98.csv": (STATSMODELS + "star98/star98.csv", None),
    "sunspots.csv": (STATSMODELS + "sunspots/sunspots.csv", None),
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


def path(name: str) -> Path:
    """The cached file ``name``, downloaded (and unzipped) the first time."""
    p = RAW / name
    if p.exists():
        return p
    RAW.mkdir(parents=True, exist_ok=True)
    url, member = FILES[name]
    data = _download(url)
    if member is None:
        p.write_bytes(data)
    else:
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            # unpack every file this zip provides, so it is downloaded once
            for other, (u, m) in FILES.items():
                if u == url and m in z.namelist():
                    (RAW / other).write_bytes(z.read(m))
    return p


def read(name: str) -> pd.DataFrame:
    if name == "ftse":
        # as Chapter 31: parse the dates, put the oldest day first
        df = pd.read_csv(path("FTSE_1984_2012.csv"), parse_dates=[0])
        return df.set_index("Date").iloc[::-1]
    if name == "famafrench":
        return pd.read_csv(path("FamaFrench.csv"))
    if name == "nsw":
        return pd.read_excel(path("NSW.xls"), "NSW")
    if name == "state_gdp":
        return pd.read_excel(path("US_state_GDP.xls"), "Sheet1")
    if name == "statecrime":
        # statsmodels.datasets.statecrime.load_pandas().data: indexed by state
        return pd.read_csv(path("statecrime.csv")).set_index("state")
    if name == "star98":
        # statsmodels' renaming: NABOVE = successes, NBELOW = failures
        df = pd.read_csv(path("star98.csv"))
        df.columns = ["NABOVE", "NBELOW"] + list(df.columns[2:])
        total, above = df["NABOVE"].copy(), df["NBELOW"].copy()
        df["NABOVE"], df["NBELOW"] = above, total - above
        return df
    if name == "sunspots":
        return pd.read_csv(path("sunspots.csv"))
    raise KeyError(name)


NSW_NAMES = {"Real income After ($)": "Income_after", "Real income Before ($)": "Income_before",
             "Education (years)": "Education"}


def draws_ch19() -> pd.DataFrame:
    """Random numbers for Chapter 19's statistics functions and tests.

    The notes draw them with ``randn``/``gamma.rvs`` and no seed. Here:
    ``x`` 1000 standard normals (moments, skewness, kurtosis), ``x10``/``y10``
    ten pairs with y = x + noise (correlations, ``linregress``), ``x100`` 100
    standard normals and ``g100`` 100 Gamma(2) draws (Kolmogorov-Smirnov).
    Shorter columns are padded with missing values.
    """
    rng = np.random.default_rng(20211)
    x = rng.standard_normal(1000)
    x10 = rng.standard_normal(10)
    y10 = x10 + rng.standard_normal(10)
    z10 = rng.standard_normal((10, 3))
    x100 = rng.standard_normal(100)
    g100 = rng.gamma(2.0, size=100)
    out = pd.DataFrame({"x": x})
    for name, v in [("x10", x10), ("y10", y10), ("x100", x100), ("g100", g100),
                    ("z1", z10[:, 0]), ("z2", z10[:, 1]), ("z3", z10[:, 2])]:
        out[name] = np.r_[v, np.full(1000 - len(v), np.nan)]
    return out


def draws_ch22() -> pd.DataFrame:
    """Chapter 22's NLLS sample: X = 10 U(0,1), y = 10 + 2 X^1.5 + e (n = 1000)."""
    rng = np.random.default_rng(20212)
    X = 10 * rng.random(1000)
    e = rng.standard_normal(1000)
    return pd.DataFrame({"X": X, "y": 10 + 2 * X ** 1.5 + e})


def write_csv() -> None:
    """CSV copies of every data set for the do-files (``<cache>/csv``)."""
    CSV.mkdir(parents=True, exist_ok=True)
    ftse = read("ftse").reset_index()
    ftse["Date"] = ftse["Date"].dt.strftime("%Y-%m-%d")
    frames = {
        "ftse": ftse,
        "famafrench": read("famafrench"),
        # the names Chapter 16 gives the columns (Stata cannot read the originals)
        "nsw": read("nsw").rename(columns=NSW_NAMES),
        "state_gdp": read("state_gdp"),
        "statecrime": read("statecrime").reset_index(),
        "star98": read("star98"),
        "sunspots": read("sunspots"),
        "draws_ch19": draws_ch19(),
        "draws_ch22": draws_ch22(),
    }
    for name, df in frames.items():
        df.to_csv(CSV / f"{name}.csv", index=False, float_format="%.17g")


if __name__ == "__main__":
    for f in FILES:
        path(f)
    write_csv()
    print(f"data in {CACHE}")
