"""Load the data of John Thompson, *Bayesian Analysis with Stata*
(Stata Press, 2014).

Stata Press publishes the book's do-files, data sets and the author's
packages (``wbs``, ``gbs``, ``mhs``, ``mcmc``, ...) on the book's support
page, https://www.stata-press.com/data/bas.html, as one zip file,
https://www.stata-press.com/data/bas/bas.zip. This module downloads that
zip once into ``~/.cache/bas-data`` (override with ``BAS_CACHE``) and keeps
its ``data/`` folder. The do-files and packages are in ``original/``.

``read("polyp")`` returns a data set as a pandas DataFrame. Stata value
labels are not applied (the columns keep Stata's numeric codes);
``read(name, labels=True)`` applies them. ``read("dudongs")`` reads
``dudongs.txt``, the WinBUGS-format data (``list(x = c(...), Y = c(...),
N = 27)``) of Chapter 8, as columns ``x`` and ``Y``.

``python bas_data.py`` downloads everything and lists the data sets.
"""

from __future__ import annotations

import io
import os
import re
import time
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd

ZIP_URL = "https://www.stata-press.com/data/bas/bas.zip"
CACHE = Path(os.environ.get("BAS_CACHE", Path.home() / ".cache" / "bas-data"))

# The files of datasets.pkg (dudongs is dudongs.txt).
DATASETS = ["asthma", "betablocker", "betablocker_mcmc", "broomrape", "diabetes", "dudongs",
            "gene", "hungarian_all", "jaw", "larynx", "oman", "polyp", "salm", "salmplus",
            "shoulder", "swiss"]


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
    return CACHE / (f"{name}.txt" if name == "dudongs" else f"{name}.dta")


def fetch_all() -> None:
    """Download the zip file and unpack its data folder (once)."""
    if all(_file(n).exists() for n in DATASETS):
        return
    CACHE.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(io.BytesIO(_download(ZIP_URL))) as z:
        for info in z.infolist():
            parts = Path(info.filename).parts
            if not info.is_dir() and "data" in parts[:-1]:
                (CACHE / parts[-1]).write_bytes(z.read(info))


def names() -> list[str]:
    return list(DATASETS)


def path(name: str) -> Path:
    name = name.removesuffix(".dta").removesuffix(".txt")
    if name not in DATASETS:
        raise KeyError(f"{name}: not one of {names()}")
    p = _file(name)
    if not p.exists():
        fetch_all()
    return p


def _read_bugs_list(text: str) -> pd.DataFrame:
    """The vectors ``name = c(...)`` of a WinBUGS ``list(...)`` as columns."""
    cols = {k: [float(v) for v in body.split(",")]
            for k, body in re.findall(r"(\w+)\s*=\s*c\(([^)]*)\)", text)}
    return pd.DataFrame(cols)


def read(name: str, labels: bool = False) -> pd.DataFrame:
    """A data set as a DataFrame; value labels applied only if ``labels``."""
    p = path(name)
    if p.suffix == ".txt":
        return _read_bugs_list(p.read_text())
    return pd.read_stata(p, convert_categoricals=labels)


if __name__ == "__main__":
    fetch_all()
    for n in names():
        print(f"{n:18s} {read(n).shape}")
    print(f"data in {CACHE}")
