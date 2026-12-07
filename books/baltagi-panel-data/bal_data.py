"""Load the data of Baltagi, *Econometric Analysis of Panel Data* (6th ed., 2021).

Springer publishes the book's six data sets in one zip,
https://extras.springer.com/downloads/sgw-extras/2021/978-3-030-53953-5 ,
but as Word (.doc) and Excel 97 (.xls) files, and the site answers scripts
with a browser check, so this module does not use it. The R package plm
(CRAN, GPL >= 2) ships the same six data sets with Baltagi's variable
names; ``read`` takes them from plm's GitHub mirror at release 2.6-7
(``data/<Name>.rda``, read with ``rdata``). They are downloaded once into
``~/.cache/baltagi-data`` (override with ``BALTAGI_CACHE``).

    from bal_data import read, names
    df = read("grunfeld")      # Grunfeld investment data, 10 firms 1935-1954

``python bal_data.py`` downloads everything and lists the data sets.
"""

from __future__ import annotations

import os
import time
import urllib.request
import warnings
from pathlib import Path

import pandas as pd
import rdata

PLM = "https://raw.githubusercontent.com/cran/plm/2.6-7/data/"
CACHE = Path(os.environ.get("BALTAGI_CACHE") or Path.home() / ".cache" / "baltagi-data")

# data set -> object in plm
DATASETS = {
    "grunfeld": "Grunfeld",
    "gasoline": "Gasoline",
    "produc": "Produc",
    "wages": "Wages",
    "cigar": "Cigar",
    "hedonic": "Hedonic",
}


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


def names() -> list[str]:
    return list(DATASETS)


def path(name: str) -> Path:
    """plm's .rda file of data set ``name``, downloaded on first use."""
    obj = DATASETS[name]
    p = CACHE / "plm" / f"{obj}.rda"
    if not p.exists():
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(PLM + f"{obj}.rda"))
    return p


def fetch_all() -> None:
    for name in names():
        path(name)


def read(name: str) -> pd.DataFrame:
    """Data set ``name`` as plm ships it (factors become categoricals)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")     # "Unknown encoding. Assumed ASCII."
        d = rdata.read_rda(path(name))[DATASETS[name]]
    d.columns = [str(c) for c in d.columns]
    return d.reset_index(drop=True)


if __name__ == "__main__":
    fetch_all()
    for name in names():
        d = read(name)
        print(f"{name:10s} {d.shape[0]:6d} x {d.shape[1]:3d}")
    print(f"data in {CACHE}")
