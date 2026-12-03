"""Download the data of Mitchell (2021) once.

Stata Press publishes the data sets of *Interpreting and Visualizing
Regression Models Using Stata*, 2nd edition, at
https://www.stata-press.com/data/ivrm2/ (``net get ivrm2``). They are
fetched from there, checked against their SHA-256 hashes and cached in
``~/.cache/ivrm2`` (or ``$IVRM2_CACHE``); the do-files in ``stata/`` read the
same folder. Chapter 19 uses NHANES II from the Stata 18 manual data
(``webuse nhanes2``), fetched from https://www.stata-press.com/data/r18/.

    python ivrm_data.py          # download everything
"""

from __future__ import annotations

import hashlib
import os
import urllib.request
from pathlib import Path

import pandas as pd

BASE = "https://www.stata-press.com/data/ivrm2/"

FILES = {
    "gss_ivrm.dta": "d59df28621f56db9e6d3ce4bbc4de7b34423eb7a679cd5f74a8ee58b8971f540",
    "opt-2by2.dta": "0958ff170a3119dd8e0dc82cc17677af40f9ad472754781bfaf74a1b6fc238bf",
    "opt-2by2by2.dta": "bbd270768e40e33cee4642ee8106bca167c33065ceae83dd29054ddb1173c889",
    "opt-2by3-ex1.dta": "87d4851acd5b8e3f974700b4b110e15406f1685ccbaae95d5f700e1d81a14c70",
    "opt-2by3-ex2.dta": "1a7a377af4551775a1c0415d14ce07773ca045a16632fd877d676e3e796d1862",
    "opt-3by2by2.dta": "b182fcfdbaf1f821322e22f8e2d92cb26e52a22f02d1909e02e84e4a932ca8eb",
    "opt-3by3.dta": "78743d2b13ecc390f10d4fad64aeed8ac107b0fc9be8b3ac73cf0a3c463a5204",
    "opt-3by3by4.dta": "5d454a6c4c9d2e2fd3c25d2c73678d218720f30bfdc527345b0b90c4e77a4512",
    "pain.dta": "850dfb17d73436916fdfa7e3c470bb4f8c624128d9716aeda45180685a79ccd6",
    "pain2.dta": "3186eccc2095d0e03e8321da1d6960859a57c85b39a5ae51d2ca49377991dc90",
    "school_math.dta": "de52c5ba91750d0bdcf7c798dba7146deef8b0d269f468401276918a807540f2",
    "school_read.dta": "fb5b4f6bd7ad292541f354eccd8053b4d78f84d605659a9877d45244f093fe19",
    "school_science.dta": "a477c66b0c69a69277db5c90fb298d760f9fcfcdfd4375552026686b90e48584",
    "school_write.dta": "558767f47701df76edf441b0e9bd09ee83ca535f6bd596017b1277a802ed8e0f",
    "sleep_cat3.dta": "ec98d81770e210823700e5c7dc958ba92cd6fce7949c50d74f3756aaa2ba8fec",
    "sleep_cat3conlin.dta": "b381562ab8fb14c495f3b44fdbbc638844c73eba034c7de9e5e801ac51fcd5b2",
    "sleep_cat3pw.dta": "4b07f366d82612e8fbf9cd0f7df36a523fb4dd478c6580eae7275b18300223e8",
    "sleep_catcat23.dta": "1446f38301a2adf790a997404f845cef71352a79a876ecd89c9a0284cadf2cbd",
    "sleep_catcat23small.dta": "ab072e64a222e49ed490dcda7b7a0b168b5cb55ea825f688aebbd814196c349c",
    "sleep_catcat33.dta": "1a7ac055c6fbf764fc9c7d04d37e3c20fa6cbdf4059cf8d5abc62965e2612b84",
    "sleep_conlin.dta": "d110b3e0d8e5879797b58573a86bee98935d479a2676a8590cbbaf22339a3790",
    "sleep_conpw.dta": "9719639c54fe4740998102d8927f6bffc4b8ae1383fc8e56f54bbc6fb2ae5bb7",
    "nhanes2.dta": "ff639159e61f07fac91544bb0ca7e6281896242d2235344a3fd92866cbc04224",
}

# Files that are not in ivrm2, by the folder they come from.
OTHER = {"nhanes2.dta": "https://www.stata-press.com/data/r18/"}


def cache_dir() -> Path:
    d = Path(os.environ.get("IVRM2_CACHE") or Path.home() / ".cache" / "ivrm2")
    d.mkdir(parents=True, exist_ok=True)
    return d


def path(name: str) -> Path:
    """Local path of one data file, downloaded on first use."""
    if not name.endswith(".dta"):
        name += ".dta"
    target = cache_dir() / name
    if not target.exists():
        req = urllib.request.Request(OTHER.get(name, BASE) + name, headers={"User-Agent": "ivrm2-data"})
        with urllib.request.urlopen(req, timeout=120) as r:
            raw = r.read()
        digest = hashlib.sha256(raw).hexdigest()
        if name in FILES and digest != FILES[name]:
            raise RuntimeError(f"{name}: SHA-256 {digest} differs from the published file")
        target.write_bytes(raw)
    return target


def load(name: str) -> pd.DataFrame:
    """Read a data set with numeric codes (value labels dropped).

    Small integer storage types (``byte``, ``int``) are widened to int64:
    Stata computes in double, and ``age * age`` in ``int8`` would wrap.
    ``float`` columns stay as stored; the do-files read the same values."""
    df = pd.read_stata(path(name), convert_categoricals=False)
    ints = df.select_dtypes("integer").columns
    df[ints] = df[ints].astype("int64")
    return df


def gss() -> pd.DataFrame:
    """The GSS extract of Chapters 1-14 and 18."""
    return load("gss_ivrm")


if __name__ == "__main__":
    for f in FILES:
        print(path(f))
