"""Load the data of Tsay, *Multivariate Time Series Analysis with R and
Financial Applications* (Wiley, 2014).

Tsay publishes the data of each chapter as one zip file on the book's page at
Chicago Booth
(https://faculty.chicagobooth.edu/ruey-s-tsay/research/multivariate-time-series-analysis-with-r-and-financial-applications).
This module downloads the seven zip files once into ``~/.cache/mts-data``
(override with ``MTS_CACHE``) and unpacks chapter N into ``<cache>/chN/``.

``read("q-gdp-ukcaus")`` reads a file the way the book's R commands do
(``read.table(..., header=T)`` for text files, ``read.csv`` for CSV);
``scan(name)`` returns the numbers of a file as R's ``scan()`` does.
``q-fdebt`` differs between Chapters 1 and 2: ask for ``ch1/q-fdebt`` or
``ch2/q-fdebt``. The R package MTS, which holds the book's functions, carries
three of these data sets too (``qgdp``, ``ibmspko``, ``tenstocks``); they are
the same numbers. ``python mts_data.py`` downloads everything and lists the
data sets and writes the CSV copies the Stata reference runs read
(``write_csv``).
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

BASE = "https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/mtsbk/"
CHAPTERS = range(1, 8)
CACHE = Path(os.environ.get("MTS_CACHE") or Path.home() / ".cache" / "mts-data")


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=900) as r:
                return r.read()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def fetch_all() -> Path:
    """Download each chapter's zip file once and unpack it into ``<cache>/chN/``."""
    for ch in CHAPTERS:
        folder = CACHE / f"ch{ch}"
        if (folder / ".done").exists():
            continue
        folder.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(io.BytesIO(_download(f"{BASE}data-ch{ch}.zip"))) as zf:
            for info in zf.infolist():
                name = Path(info.filename).name
                if not info.is_dir() and name and not name.startswith("."):
                    (folder / name).write_bytes(zf.read(info))
        (folder / ".done").touch()
    return CACHE


def _files() -> dict[str, list[Path]]:
    """File stem -> the chapter copies of that file."""
    fetch_all()
    out: dict[str, list[Path]] = {}
    for ch in CHAPTERS:
        for p in sorted((CACHE / f"ch{ch}").iterdir()):
            if not p.name.startswith("."):
                out.setdefault(p.stem, []).append(p)
    return out


def names() -> list[str]:
    """Every data file, by name without extension. A file that two chapters
    ship with different contents is listed once per chapter, as ``chN/name``."""
    out = []
    for stem, copies in _files().items():
        if len({p.read_bytes() for p in copies}) == 1:
            out.append(stem)
        else:
            out += [f"{p.parent.name}/{stem}" for p in copies]
    return sorted(out, key=str.lower)


def path(name: str) -> Path:
    """The raw file of a data set (``name`` or ``chN/name``)."""
    chapter, _, stem = name.rpartition("/")
    copies = _files().get(stem)
    if not copies:
        raise KeyError(f"{name}: no such data file")
    if chapter:
        copies = [p for p in copies if p.parent.name == chapter]
        if not copies:
            raise KeyError(f"{name}: not in {chapter}")
    elif len({p.read_bytes() for p in copies}) > 1:
        raise KeyError(f"{name}: the chapters ship different versions; "
                       f"ask for one of {[f'{p.parent.name}/{stem}' for p in copies]}")
    return copies[0]


def _numeric(token: str) -> bool:
    try:
        float(token)
        return True
    except ValueError:
        return False


def read(name: str, header: bool | None = None) -> pd.DataFrame:
    """A data file as R reads it: ``.csv`` like ``read.csv``; text files like
    ``read.table`` (whitespace-separated, ``#`` starts a comment). ``header``
    defaults to True when the first line holds a word that is not a number;
    without a header the columns are ``V1``, ``V2``, ... as in R. A header
    one field shorter than the rows makes the first column the row names."""
    p = path(name)
    if p.suffix.lower() == ".csv":
        return pd.read_csv(p)
    first = ""
    with open(p, encoding="latin-1") as f:
        for line in f:
            if line.strip() and not line.lstrip().startswith("#"):
                first = line
                break
    if header is None:
        header = not all(_numeric(t) for t in first.split())
    d = pd.read_csv(p, sep=r"\s+", header=0 if header else None, comment="#",
                    engine="python", encoding="latin-1")
    if not header:
        d.columns = [f"V{j + 1}" for j in range(d.shape[1])]
    return d


def scan(name: str) -> np.ndarray:
    """All numbers of a text file in reading order, as R's ``scan()`` returns them."""
    return np.array(path(name).read_text(encoding="latin-1").split(), dtype=float)


# The data sets the chapter scripts use; ``write_csv`` copies them for Stata.
STATA_DATA = ["q-gdpunemp", "q-gdp-ukcaus", "m-dec15678-6111", "m-ibmko-0111", "ushog",
              "m-pce", "m-dspi", "m-hsmort7112", "q-ungdp-4812", "m-bnd", "q-4macro",
              "m-amdur", "m-gasoil", "m-tenstocks", "m-unempstatesAdj", "m-ibmsp-6111",
              "m-dec125910-6111", "m-ibmspko-6111"]


def write_csv() -> Path:
    """CSV copies of :data:`STATA_DATA` in ``<cache>/csv/`` (``%.17g``), read by
    the Stata reference runs in ``stata/`` with ``import delimited ..., asdouble``."""
    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    for n in STATA_DATA:
        read(n).to_csv(out / f"{n}.csv", index=False, float_format="%.17g")
    return out


def _shape(x) -> str:
    if isinstance(x, pd.DataFrame):
        return f"{x.shape[0]} x {x.shape[1]}"
    return f"{type(x).__name__} of {len(x)}"


if __name__ == "__main__":
    fetch_all()
    write_csv()
    failed = []
    for n in names():
        try:
            print(f"{n:28s} {_shape(read(n))}")
        except Exception as exc:  # report and go on
            failed.append(n)
            print(f"{n:28s} cannot be read ({type(exc).__name__}: {exc})")
    print(f"{len(names())} data sets in {CACHE}" + (f"; unreadable: {', '.join(failed)}" if failed else ""))
