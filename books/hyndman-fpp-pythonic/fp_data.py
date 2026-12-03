"""Load the data of Hyndman, Athanasopoulos, Garza, Challu, Mergenthaler and
Olivares, *Forecasting: Principles and Practice, the Pythonic Way* (2025).

The book publishes every data set it uses as one archive,
<https://otexts.com/fpppy/data/fpppy_data.zip>. This module downloads it once
into ``~/.cache/fpppy-data`` (override with ``FPPPY_CACHE``), checks it
against the SHA-256 of the copy the scripts were written against, and unpacks
it. ``read(name)`` returns ``data/<name>.csv`` as a DataFrame.

``save(name, frame)`` writes the series of one example to
``<cache>/csv/<name>.csv`` for the do-files in ``stata/``, so that both
programs read exactly the same numbers: run a chapter script before its
do-file.
"""

from __future__ import annotations

import hashlib
import os
import time
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd

URL = "https://otexts.com/fpppy/data/fpppy_data.zip"
SHA256 = "1fb8e13d1bae48fabc5261a48cd2b6e2da22609746e6c655b53b2aa3f8bcc9b1"
CACHE = Path(os.environ.get("FPPPY_CACHE", Path.home() / ".cache" / "fpppy-data"))
CSV = CACHE / "csv"


def _download(url: str, tries: int = 4) -> bytes:
    # otexts.com drops connections whose agent looks like a full browser
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(req, timeout=600) as r:
                return r.read()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def ensure() -> Path:
    data = CACHE / "data"
    if (data / "US_change.csv").exists():
        return data
    CACHE.mkdir(parents=True, exist_ok=True)
    blob = _download(URL)
    digest = hashlib.sha256(blob).hexdigest()
    if digest != SHA256:
        print(f"warning: {URL} has changed since these scripts were written "
              f"(sha256 {digest}); numbers may differ")
    (CACHE / "fpppy_data.zip").write_bytes(blob)
    with zipfile.ZipFile(CACHE / "fpppy_data.zip") as z:
        z.extractall(CACHE)
    return data


def read(name: str, **kwargs) -> pd.DataFrame:
    return pd.read_csv(ensure() / f"{name}.csv", **kwargs)


def save(name: str, frame: pd.DataFrame) -> Path:
    """Write the series of one example for the do-files (``t`` = 1, 2, ...)."""
    CSV.mkdir(parents=True, exist_ok=True)
    out = frame.reset_index(drop=True).copy()
    out.insert(0, "t", range(1, len(out) + 1))
    path = CSV / f"{name}.csv"
    out.to_csv(path, index=False, float_format="%.17g")
    return path


if __name__ == "__main__":
    print(ensure())
