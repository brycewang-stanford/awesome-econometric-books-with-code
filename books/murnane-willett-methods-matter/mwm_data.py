"""Load the data of Murnane and Willett, *Methods Matter* (Oxford University Press, 2011).

UCLA's Office of Advanced Research Computing distributes the book's data, with
the authors' permission, on its textbook-examples page
(https://stats.oarc.ucla.edu/other/examples/methods-matter/). The Stata
version is one zip file of seven ``.dta`` files, one per chapter that has an
example (chapters 4 and 7-12).

This module downloads that zip once into ``~/.cache/mwm-data`` (override with
``MWM_CACHE``) and unpacks it there. UCLA's certificate chain ends in a root
that some systems (macOS's ``/etc/ssl/cert.pem``) do not have; when Python
refuses it, the Wayback Machine's copy of the same zip file is used.

    from mwm_data import read
    df = read("ch4_nyvoucher")       # the New York Scholarship Program, chapter 4

``python mwm_data.py`` downloads everything and lists the data sets.
"""

from __future__ import annotations

import io
import os
import time
import urllib.error
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd

URL = "https://stats.oarc.ucla.edu/wp-content/uploads/2016/02/stata_data.zip"
WAYBACK = "https://web.archive.org/web/20240727190927id_/" + URL
CACHE = Path(os.environ.get("MWM_CACHE", Path.home() / ".cache" / "mwm-data"))

# data set -> what it is (chapter of the book)
DATASETS = {
    "ch4_nyvoucher": "Ch. 4: New York Scholarship Program, vouchers and achievement",
    "ch7_sfa": "Ch. 7: Success for All, a school-randomized reading program",
    "ch8_dynarski": "Ch. 8: Dynarski, Social Security student benefit and college",
    "ch9_angrist": "Ch. 9: Angrist and Lavy, class size (Maimonides' rule)",
    "ch10_dee": "Ch. 10: Dee, college attendance and civic engagement (IV)",
    "ch11_colombia_voucher": "Ch. 11: Colombia PACES secondary-school vouchers",
    "ch12_catholic": "Ch. 12: Catholic high schools and achievement (NELS:88)",
}


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=600) as r:
                return r.read()
        except OSError as exc:
            if attempt == tries - 1 or "CERTIFICATE_VERIFY_FAILED" in str(exc):
                raise
            time.sleep(3 ** attempt)
    raise RuntimeError("unreachable")


def _zip() -> bytes:
    try:
        return _download(URL)
    except urllib.error.URLError as exc:
        if "CERTIFICATE_VERIFY_FAILED" not in str(exc):
            raise
        return _download(WAYBACK)


def fetch_all() -> None:
    """Download and unpack the zip file (once)."""
    if all((CACHE / f"{n}.dta").exists() for n in DATASETS):
        return
    CACHE.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(io.BytesIO(_zip())) as z:
        for info in z.infolist():
            name = Path(info.filename).name
            if name.endswith(".dta") and not info.is_dir():
                (CACHE / name).write_bytes(z.read(info))


def names() -> list[str]:
    return list(DATASETS)


def path(name: str) -> Path:
    if name not in DATASETS:
        raise KeyError(f"unknown data set {name!r}; see names()")
    p = CACHE / f"{name}.dta"
    if not p.exists():
        fetch_all()
    return p


def read(name: str) -> pd.DataFrame:
    """A data set as Stata's ``use`` reads it (value labels not applied)."""
    return pd.read_stata(path(name), convert_categoricals=False)


if __name__ == "__main__":
    fetch_all()
    for n in names():
        d = read(n)
        print(f"{n:24s} {d.shape[0]:>7d} x {d.shape[1]:<3d} {DATASETS[n]}")
    print(f"data in {CACHE}")
