"""Load the data of Cameron and Trivedi, *Microeconometrics: Methods and Applications*.

The authors publish every program and data set of the book as one zip file,
``mma10252005.zip``, on the book's site
(https://cameron.econ.ucdavis.edu/mmabook/mmaprograms.html). This module
downloads it once into ``~/.cache/mma-data`` (override with ``MMA_CACHE``)
and unpacks it there. ``python mma_data.py`` does that (and fetches the later chapter 26-27 files); run it once before
the Stata do-files, which read the same cache.

``read("qreg0902.dta")`` reads a Stata file; ``read("mma04p1wls.asc",
names=["y", "x", "e", "u"])`` reads a free-format ASCII file written by
Stata's ``outfile`` (no header, whitespace separated), as ``infile`` does.
Numeric columns are returned as ``float64`` (Stata evaluates expressions in
double precision).
"""

from __future__ import annotations

import os
import time
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

BASE = "https://cameron.econ.ucdavis.edu/mmabook/"
URL = BASE + "mma10252005.zip"
# Chapters 26 and 27 were posted after the zip: their files are downloaded
# one by one from the same page.
EXTRA = ["mma26p1melogit.do", "mma26p1melogit.txt", "mma27p1milinear.do", "mma27p1milinear.txt",
         "mma27p3milogit.do", "mma27p3milogit.txt"] + [f"mma27{k}{i}.asc" for k in ("linear", "logit")
                                                         for i in range(1, 5)]
CACHE = Path(os.environ.get("MMA_CACHE") or Path.home() / ".cache" / "mma-data")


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


def _cached(filename: str) -> Path | None:
    """The file in the cache, its name matched without regard to case: the
    zip's names are not consistently cased (NLDATA.ASC), which macOS ignores
    but Linux does not."""
    path = CACHE / filename
    if path.exists():
        return path
    if CACHE.is_dir():
        for p in CACHE.iterdir():
            if p.name.lower() == filename.lower():
                return p
    return None


def fetch(filename: str) -> Path:
    """Path of a file of the authors' zip in the cache, downloading it once."""
    path = _cached(filename)
    if path is None and filename in EXTRA:
        CACHE.mkdir(parents=True, exist_ok=True)
        (CACHE / filename).write_bytes(_download(BASE + filename))
        path = CACHE / filename
    if path is None:
        CACHE.mkdir(parents=True, exist_ok=True)
        archive = CACHE / "mma10252005.zip"
        if not archive.exists():
            tmp = archive.with_suffix(".part")
            tmp.write_bytes(_download(URL))
            tmp.replace(archive)
        with zipfile.ZipFile(archive) as z:
            z.extractall(CACHE)
        path = _cached(filename)
    if path is None:
        raise FileNotFoundError(filename)
    return path


def _float(df: pd.DataFrame) -> pd.DataFrame:
    for col in df.columns:
        if pd.api.types.is_numeric_dtype(df[col]) and not pd.api.types.is_bool_dtype(df[col]) \
                and df[col].dtype != np.float64:
            df[col] = df[col].astype(float)
    return df


def read(filename: str, names=None, **kwargs) -> pd.DataFrame:
    path = fetch(filename)
    if path.suffix.lower() == ".dta":
        kwargs.setdefault("convert_categoricals", False)
        df = pd.read_stata(path, **kwargs)
    else:
        # free format, as Stata's infile reads it: whitespace-separated tokens
        # in order, whatever the line breaks ("." is missing)
        tokens = path.read_text().split()
        values = np.array([np.nan if t == "." else float(t) for t in tokens])
        df = pd.DataFrame(values.reshape(-1, len(names)), columns=names)
    return _float(df)


if __name__ == "__main__":
    for name in ["readme.txt"] + EXTRA:
        fetch(name)
    print(CACHE)


def read_dct(dct: str, dat: str) -> pd.DataFrame:
    """Read a fixed-format file through a Stata dictionary, as ``infile using``
    does: ``_column(c) name %wf`` items (the do-files ``set type double``, so
    Stata stores them in double precision too)."""
    import re

    specs, names = [], []
    for line in fetch(dct).read_text(errors="replace").splitlines():
        m = re.match(r"\s*_column\((\d+)\)\s+(\w+)\s+%(\d+)f", line)
        if m:
            c, name, w = int(m.group(1)), m.group(2), int(m.group(3))
            specs.append((c - 1, c - 1 + w))
            names.append(name)
    df = pd.read_fwf(fetch(dat), colspecs=specs, names=names, header=None, na_values=["."])
    return df.apply(pd.to_numeric, errors="coerce").astype(np.float64)
