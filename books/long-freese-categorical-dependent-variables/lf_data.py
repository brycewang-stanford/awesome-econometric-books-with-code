"""Download the data of Long and Freese (2014) once.

The book's data sets ship in Long's Stata package ``spost13_do``
(``net get spost13_do, from(http://www.indiana.edu/~jslsoc/stata)``). That
site no longer serves the files, so they are fetched from the Internet
Archive's copy of it (November 2019, the 2014-08-05 release of the package)
and checked against their SHA-256 hashes. They are cached in
``~/.cache/spost13`` (or ``$SPOST13_CACHE``); the do-files in ``stata/``
read the same folder.

    python lf_data.py          # download everything
"""

from __future__ import annotations

import hashlib
import os
import urllib.request
from pathlib import Path

import pandas as pd

ARCHIVE = "http://web.archive.org/web/20191117id_/http://www.indiana.edu:80/~jslsoc/stata/spex_data/"

FILES = {
    "binlfp4-missing.dta": "3378c226627198880d889ceb47c356214c6828e873aae797606d3ff967f5d68c",
    "binlfp4.dta": "849fbb662ea256042da2e9a4c37db415b030bedb4812b56ada4e2fbea2bf22d5",
    "couart4.dta": "b5457e6e46aa8eb3c3eb80204f2a75206f9f036bb24d31e70b1d74a18c67f1cc",
    "couexposure4.dta": "783d9683936e40990fb95705b6ecbdcb40f6ff74b15b04bb56a6d28b5d86b18c",
    "gssclass4.dta": "10ddc022b8de073dc90c9a1de3160f6e45a21275c8f1272b190dcbb6dbf132a2",
    "gsskidvalue4.dta": "ddfd55dc8f6aae31eb1f2a9e2780eacbb01962067ea705dcc7fca6fd2d01f741",
    "lfpgraph4.dta": "036980a19942d9360b1bd08859191c858f6ac0236958cff01690a40196f62ae1",
    "partyid4.dta": "7fe99accdd233db0d88a8e53909fe748b409ce4755332ea26b4bd449c972ed15",
    "recodedata4.dta": "7a75a0a36472b8b5430b7bdec004bc11d9463ef1bbcd5f8f9818e2e7314e26b6",
    "science4.dta": "88576a4a7d3b61aed79e7ae5ce2c8abc1d3309338eda63e5d676192b16fe8af2",
    "svyhrs4.dta": "4910465c4b1f80fe10e2939f357dc9fce0f653da9ed07bdf5e1c56b5da2c53ba",
    "travel4.dta": "c6f3e0670a4da2a2a6d8a84c4c987ff49ffa60e7b7998a241794039e27610db9",
    "travel4case.dta": "f015193c5639753a9902b1ba5b520f2f525502283b69fe3373c9470aa9298ed2",
    "wlsrank4.dta": "a86836aaaa6c9e34c8fba5e544d9e09a522e21789cc8ecb15b070687738b6117",
}


def cache_dir() -> Path:
    d = Path(os.environ.get("SPOST13_CACHE") or Path.home() / ".cache" / "spost13")
    d.mkdir(parents=True, exist_ok=True)
    return d


def path(name: str) -> Path:
    """Local path of one data file, downloaded on first use."""
    if not name.endswith(".dta"):
        name += ".dta"
    target = cache_dir() / name
    if not target.exists():
        req = urllib.request.Request(ARCHIVE + name, headers={"User-Agent": "spost13-data"})
        with urllib.request.urlopen(req, timeout=120) as r:
            raw = r.read()
        digest = hashlib.sha256(raw).hexdigest()
        if digest != FILES[name]:
            raise RuntimeError(f"{name}: SHA-256 {digest} differs from the 2014 release")
        target.write_bytes(raw)
    return target


def load(name: str, labels: bool = False) -> pd.DataFrame:
    """Read a data set; numeric codes unless ``labels=True``.

    Stata stores small integers as ``byte`` / ``int``; read as ``int8`` /
    ``int16`` they would overflow silently in arithmetic (``age ** 2`` with
    ages up to 89 wraps around in ``int8``), where Stata computes in double.
    Integer columns are therefore widened to int64 (the values are
    unchanged)."""
    df = pd.read_stata(path(name), convert_categoricals=labels)
    ints = df.select_dtypes("integer").columns
    df[ints] = df[ints].astype("int64")
    return df


if __name__ == "__main__":
    for f in FILES:
        print(path(f))
