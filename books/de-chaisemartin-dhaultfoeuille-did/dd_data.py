"""Load the data of de Chaisemartin and D'Haultfœuille, *Causal Inference with
Differences-in-Differences* (Princeton University Press, 2026).

The authors distribute the book's four application data sets and their
do-files as the SSC package ``cc_xd_didtextbook`` (one zip file,
Distribution-Date 20260428). This module downloads that zip once, checks its
SHA-256, and unpacks the ``.dta`` files into ``~/.cache/dcdh-did-data``
(override with ``DCDH_DID_CACHE``). ``python dd_data.py`` does it for all
four; run it once before the Stata do-files, which read the same cache.

``read("wolfers")`` returns a data set as ``pd.read_stata`` reads it.
"""

from __future__ import annotations

import hashlib
import io
import os
import time
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd

URL = "http://fmwww.bc.edu/repec/bocode/c/cc_xd_didtextbook.zip"
SHA256 = "71f040d8cbeb6b6b533d0314b616f01e7d3798bf6087c2e6b29b8a7b73ea25ab"
CACHE = Path(os.environ.get("DCDH_DID_CACHE") or Path.home() / ".cache" / "dcdh-did-data")

FILES = {
    "moser_voena": "Moser and Voena 2012/moser_voena_didtextbook.dta",
    "gentzkow": "Gentzkow et al 2011/gentzkowetal_didtextbook.dta",
    "wolfers": "Wolfers 2006/wolfers2006_didtextbook.dta",
    "pierce_schott": "Pierce and Schott 2016/pierce_schott_didtextbook.dta",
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


def fetch_all() -> None:
    """Download the SSC zip once and unpack the four data sets into the cache."""
    if all((CACHE / Path(f).name).exists() for f in FILES.values()):
        return
    raw = _download(URL)
    digest = hashlib.sha256(raw).hexdigest()
    if digest != SHA256:
        raise RuntimeError(f"cc_xd_didtextbook.zip changed on SSC (sha256 {digest}); "
                           "check the new version before updating SHA256")
    CACHE.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        for rel in FILES.values():
            data = z.read(f"cc_xd_didtextbook/Data sets/{rel}")
            tmp = CACHE / (Path(rel).name + ".part")
            tmp.write_bytes(data)
            tmp.replace(CACHE / Path(rel).name)


def path(name: str) -> Path:
    fetch_all()
    return CACHE / Path(FILES[name]).name


def read(name: str) -> pd.DataFrame:
    """One of the four data sets: moser_voena, gentzkow, wolfers, pierce_schott."""
    return pd.read_stata(path(name), convert_categoricals=False)


if __name__ == "__main__":
    fetch_all()
    for k in FILES:
        print(k, read(k).shape)
