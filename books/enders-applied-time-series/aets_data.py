"""Load the data of Enders, *Applied Econometric Time Series* (4th ed., Wiley, 2015).

Enders publishes the book's data as Excel files on the book's site
(https://time-series.net/data_sets). This module downloads them once into
``~/.cache/aets-data`` (override with ``AETS_CACHE``) and reads them with
pandas: ``.xls`` files need the ``xlrd`` package, ``.xlsx`` files
``openpyxl``.

``read("quarterly")`` returns the first sheet of a file as a DataFrame, with
the column names of the spreadsheet (the RATS programs in ``original/`` read
the same sheets with ``data(format=xls,org=columns)``). ``names()`` lists the
data sets; ``CHAPTER`` says which chapter of the book uses each one.
``python aets_data.py`` downloads everything, lists the data sets and
writes a CSV copy of each (numeric columns, lower-case names) into
``<cache>/csv`` for the Stata reference runs in ``stata/``.

The site sometimes answers with a web page instead of the spreadsheet (as it
did on GitHub's servers). Such an answer is never cached; it is treated as a
failed download (``URLError``), so ``tools/compare.py`` reports the book as
``NO DATA`` instead of failing. The Wayback Machine has no copy of these files.
"""

from __future__ import annotations

import os
import time
import urllib.error
import urllib.request
import warnings
from pathlib import Path

import pandas as pd

BASE = "https://time-series.net/assets/docs/"
# data set -> (file on the site, chapter of the book), in the order of the site's list
FILES = {
    "quarterly": ("quarterly.7775706.xls", 1), "real": ("Real.38134309.xls", 1),
    "y_break": ("y_break.38134409.xls", 2), "sim_2": ("Sim_2.38134535.xls", 2),
    "exrates_daily": ("ExRatesdaily.38134659.xls", 3), "nyse_returns": ("NYSEReturns.38135430.xlsx", 3),
    "oil": ("oil.38135455.xls", 3),
    "break": ("Break.39103507.xls", 4), "panel": ("Panel.38135732.xls", 4),
    "rgdp": ("rgdp.350347.xls", 4), "laglength": ("LAGLENGTH.351221.xls", 4),
    "erstest": ("ERSTEST.119153227.XLS", 4),
    "italy": ("italy.38140052.xls", 5), "terrorism": ("Terrorism.38140308.XLS", 5),
    "enders_holt": ("Enders_Holt.312103142.xls", 5), "exrates": ("EXRATES.285170119.xls", 5),
    "coint6": ("Coint6.38140536.xls", 6), "coint_ppp": ("Coint_ppp.38141045.xlsx", 6),
    "lstarbreak": ("lstarBreak.38141158.xls", 7), "terror_types": ("Terror_types.38141247.xls", 7),
    "sim_tar": ("Sim_TAR.38141422.xls", 7), "taylor": ("Taylor.38141508.xls", 7),
    "unrate": ("UNRATE.119153930.xls", 7), "granger": ("enders_granger.38142202.XLS", 7),
    "lstar": ("LSTAR.280141505.xls", 7),
}
CHAPTER = {name: ch for name, (_, ch) in FILES.items()}
# first bytes of a spreadsheet: .xls (OLE2), .xls of Excel 5 without the OLE2 wrapper, .xlsx (zip)
SIGNATURES = (b"\xd0\xcf\x11\xe0", b"\x09\x04\x06\x00", b"PK\x03\x04")
CACHE = Path(os.environ.get("AETS_CACHE", Path.home() / ".cache" / "aets-data"))


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=300) as r:
                blob = r.read()
            if not blob.startswith(SIGNATURES):
                raise urllib.error.URLError(f"{url} answered with {len(blob)} bytes that are not a "
                                            f"spreadsheet (a web page?): {blob[:80]!r}")
            return blob
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def names() -> list[str]:
    return list(FILES)


def path(name: str) -> Path:
    """The cached spreadsheet of a data set (downloaded once)."""
    if name not in FILES:
        raise KeyError(f"{name}: not one of {list(FILES)}")
    file = FILES[name][0]
    p = CACHE / file
    if p.exists() and not p.read_bytes()[:4].startswith(SIGNATURES):
        p.unlink()   # a web page cached by an earlier version of this module
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(BASE + file))
    return p


def fetch_all() -> Path:
    for name in FILES:
        path(name)
    return CACHE


def read(name: str) -> pd.DataFrame:
    """The first sheet of a data set's spreadsheet (the others are empty).

    The ``.xls`` files need ``xlrd``: three of them (``y_break``, ``sim_2``,
    ``lstar``) are in the old Excel 5 format, which pandas' other reader,
    calamine, cannot open."""
    p = path(name)
    if p.suffix.lower() != ".xls":
        return pd.read_excel(p, sheet_name=0)
    try:
        import xlrd  # noqa: F401
    except ImportError as exc:
        raise ImportError("reading the book's .xls files needs xlrd: pip install xlrd") from exc
    with warnings.catch_warnings():   # pandas 3.1 marks its xlrd engine deprecated
        warnings.simplefilter("ignore")
        return pd.read_excel(p, sheet_name=0, engine="xlrd")


def frame(name: str) -> pd.DataFrame:
    """The numeric columns of a data set with lower-case names, the
    spreadsheet's date columns left out (RATS sets the calendar itself).
    Text such as ``na`` becomes missing."""
    d = read(name)
    out = {}
    for c in d.columns:
        col = d[c]
        if pd.api.types.is_datetime64_any_dtype(col) or pd.api.types.is_timedelta64_dtype(col):
            continue
        if c.lower() in ("date", "entry", "observation_date"):
            continue
        out[c.lower()] = pd.to_numeric(col, errors="coerce")
    return pd.DataFrame(out)


def write_csv() -> Path:
    """CSV copies of every data set (``frame``) for the Stata do-files."""
    target = CACHE / "csv"
    target.mkdir(parents=True, exist_ok=True)
    for n in names():
        frame(n).to_csv(target / f"{n}.csv", index=False, float_format="%.17g")
    return target


def _shape(x) -> str:
    if isinstance(x, pd.DataFrame):
        return f"{x.shape[0]} x {x.shape[1]}"
    return f"{type(x).__name__} of {len(x)}"


if __name__ == "__main__":
    fetch_all()
    failed = []
    for n in names():
        try:
            print(f"{n:28s} {_shape(read(n))}")
        except Exception as exc:  # report and go on
            failed.append(n)
            print(f"{n:28s} cannot be read ({type(exc).__name__}: {exc})")
    print(f"{len(names())} data sets in {CACHE}" + (f"; unreadable: {', '.join(failed)}" if failed else ""))
    if not failed:
        print(f"CSV copies for Stata in {write_csv()}")
