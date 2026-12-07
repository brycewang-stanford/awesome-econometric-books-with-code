"""Load the data of Kohler, Kreuter and Haensch, *Data Analysis Using
Stata*, 4th edition (Stata Press, 2026).

Stata Press publishes the book's do-files and data on the book's support
page, https://www.stata-press.com/data/daus4.html, as one zip file,
https://www.stata-press.com/data/daus4/daus4.zip (the packages ``data``,
``kkhsoep1`` and ``kkhsoep2`` of ``net from
https://www.stata-press.com/data/daus4/``). This module downloads that zip
once into ``~/.cache/daus-data`` (override with ``DAUS_CACHE``) and keeps
the data from it, in the same folders (the German Socio-Economic Panel
extract is in ``kkhsoep/``). The do-files are in ``original/``.

``read("data1")`` returns a data set as a pandas DataFrame;
``read("kkhsoep/ap")`` one file of the GSOEP extract. Stata value labels
are not applied (the columns keep Stata's numeric codes);
``read(name, labels=True)`` applies them.

The files the data-import chapter reads (``popst1.raw`` ... ``popst6.raw``,
``popst1.xls``, ``popst1.sav``, ``popst1.v8xpt``, the ``.dct`` dictionaries,
``iso8859.txt``) are not tables pandas reads in one way: ``path(name)``
gives their place in the cache, ``raw_files()`` lists them.

``python daus_data.py`` downloads everything and lists the data sets.
"""

from __future__ import annotations

import io
import os
import time
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd

ZIP_URL = "https://www.stata-press.com/data/daus4/daus4.zip"
CACHE = Path(os.environ.get("DAUS_CACHE", Path.home() / ".cache" / "daus-data"))

# The data sets of data.pkg.
BOOK = ["analwe", "anscombe", "beatles", "berlin", "communities", "data1", "data2agg", "data2w",
        "diary", "freqwe", "iso8859", "ka_temp", "mdb", "pequiv07kkh", "popst1", "progex", "qplot",
        "titanic", "titanic2", "who"]
# kkhsoep1.pkg and kkhsoep2.pkg: for each wave a..z (1984-2009) the household
# gross file, the person file and the equivalent-income file, the same for the
# second sample (ba..bk), and the tracking file ppfad.
WAVES = [*"abcdefghijklmnopqrstuvwxyz"]
SOEP = (["kkhsoep/ppfad"]
        + [f"kkhsoep/{w}{s}" for w in WAVES for s in ("hbrutto", "p", "pequiv")]
        + [f"kkhsoep/b{w}{s}" for w in "abcdefghijk" for s in ("hbrutto", "p", "pequiv")])
# Input files of the data-import chapter, kept as downloaded.
RAW = ["popst1.raw", "popst2.raw", "popst3.raw", "popst4.raw", "popst5.raw", "popst6.raw",
       "popst1.xls", "popst1.sav", "popst1.v8xpt", "popst5kkh.dct", "popst6kkh.dct",
       "iso8859.txt", "data1.sum"]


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


def fetch_all() -> None:
    """Download the zip file and unpack its data (once)."""
    marker = CACHE / ".complete"
    if marker.exists():
        return
    CACHE.mkdir(parents=True, exist_ok=True)
    wanted = {f"{n}.dta" for n in BOOK + SOEP} | set(RAW)
    with zipfile.ZipFile(io.BytesIO(_download(ZIP_URL))) as z:
        for info in z.infolist():
            rel = "/".join(Path(info.filename).parts[1:])  # drop the top folder daus4/
            if not info.is_dir() and rel in wanted:
                out = CACHE / rel
                out.parent.mkdir(parents=True, exist_ok=True)
                out.write_bytes(z.read(info))
    marker.touch()


def names() -> list[str]:
    """The Stata data sets: the book's, then the GSOEP extract."""
    return BOOK + SOEP


def raw_files() -> list[str]:
    return list(RAW)


def path(name: str) -> Path:
    if name in RAW:
        rel = name
    else:
        name = name.removesuffix(".dta")
        if name not in BOOK and name not in SOEP:
            raise KeyError(f"{name}: not a data set of the book (see names() and raw_files())")
        rel = f"{name}.dta"
    p = CACHE / rel
    if not p.exists():
        fetch_all()
    return p


def read(name: str, labels: bool = False) -> pd.DataFrame:
    """A Stata data set as a DataFrame; value labels applied only if ``labels``."""
    if name in RAW:
        raise ValueError(f"{name} is an input file of the data-import chapter: use path()")
    return pd.read_stata(path(name), convert_categoricals=labels)


if __name__ == "__main__":
    fetch_all()
    for n in names():
        print(f"{n:22s} {read(n).shape}")
    for n in RAW:
        print(f"{n:22s} {path(n).stat().st_size} bytes")
    print(f"data in {CACHE}")
