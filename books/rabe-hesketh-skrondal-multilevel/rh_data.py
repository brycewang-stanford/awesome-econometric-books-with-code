"""Download the data of Rabe-Hesketh & Skrondal (2022) once.

Stata Press publishes the data sets and do-files of *Multilevel and
Longitudinal Modeling Using Stata*, 4th edition, at
https://www.stata-press.com/data/mlmus4/ (``net from
https://www.stata-press.com/data/mlmus4/``). They are fetched from there,
checked against their SHA-256 hashes and cached in ``~/.cache/mlmus4`` (or
``$MLMUS4_CACHE``); the do-files in ``stata/`` read the same folder.

    python rh_data.py          # download everything
"""

from __future__ import annotations

import hashlib
import os
import urllib.request
from pathlib import Path

import pandas as pd

BASE = "https://www.stata-press.com/data/mlmus4/"

FILES = {
    "angina8.dta": "b55d565c9da5443ab7675bde0839fd61d17a745ac6b6383e511a752b9f2e0c20",
    "asian.dta": "ced2f3c627a480f1dc32e7f91b7505c6a9bb04f562a93a38f9956376d60ed49a",
    "crime.dta": "77824e996e17dacce6f5fcef34820b4095544d25cf0c9cbc236ed002405fcbd2",
    "divorce.dta": "d5b7044ed064d105f05f99f96f2d1ea271f94b6f9ac3437707b82245309eb59e",
    "drvisits.dta": "19f301123eec85984d181c7e179e05e3881c3c1fac3760583584205155589793",
    "essays.dta": "4e4d5dc37889d95f0a93c28989a538cff188d7af1f4c0ea4e09a405b358a5a93",
    "faculty.dta": "15d22c0d6ecbe6ac548a801f31f985c50c7efe375dfcf01a7d6fbd0b1b643ef6",
    "fife.dta": "8f710b365cb33d8fede3dec12a61b18e8b7a9e3668474d670c6b46be5b1e6d21",
    "garrett.dta": "d2907e8a161117f7f4d3627029f3bfd92cc121da261be52988cac6073a9f6d70",
    "gcse.dta": "c9a2bb4abd4caf01121d1441e3a85f0d1ffdb28e06170c0be118a421e9b72363",
    "grunfeld.dta": "d57869e6d448b36e112cb95c186b8ead293e379da1ff938db51d945594a1394d",
    "guatemala.dta": "a8228cbadf0bc063d5bf305b9f1105534fac51e359210107aee78e659996508a",
    "kenya.dta": "c40d439b350d2b24c893f468e22f96434a0c1f9672de1fbb5aa577987884345a",
    "minwage.dta": "1729a818b9f349004a5a8e5ddb99e26c0c48c3dfba4d61b2363dc203d1d40ccc",
    "mortality.dta": "d2fd1283e65f0e18a6537483a26877676c151b9abb2b8c5af29aba5de05509f4",
    "pefr.dta": "96fa0bfd6262d8cf2de9f4361864efa10641f31cc89af2b65a2691f20b4d39a2",
    "promotion.dta": "f0de4284eb8402fb8ee545299d90e8519030686220defc675890e123aaf43b50",
    "schiz.dta": "928c952692afb6a61a8fceabd5ada7b97f8cda65e3229103253363bbd1e4b4df",
    "smoking.dta": "1bcd3df85743f0a40bdfac0f0a3c81a695ff54f1e766f3f59f29ac25bb873674",
    "toenail.dta": "f2243f6ceb36771a2a75b325b5c648e2ec4cdeca20da778f3e428f3f987ca613",
    "travel1.dta": "70c8c48eff4a49660e6e712c555c6357d6115ab82173e90cd8562cb6be95cde1",
    "travel2.dta": "248ea619ad18b375ae262538273102b315639e1f53f2f98cda2d178c896b2448",
    "wagepan.dta": "5faeaa6fb2141b8bc4ce14d9823937c17a422aa45a0c4626aa99b5c879c27170",
    "womenlf.dta": "6005cab91a322efd236f5899316c506e58cc1f42aef6000bc0ae1befbd976f53",
    "yogurt.dta": "6eedab3ca5d49a558b841457d27f92522b7bf49171e1f45b2d11c25545e429f0",
}


def cache_dir() -> Path:
    d = Path(os.environ.get("MLMUS4_CACHE") or Path.home() / ".cache" / "mlmus4")
    d.mkdir(parents=True, exist_ok=True)
    return d


def path(name: str) -> Path:
    """Local path of one data file, downloaded on first use."""
    if not name.endswith(".dta"):
        name += ".dta"
    target = cache_dir() / name
    if not target.exists():
        req = urllib.request.Request(BASE + name, headers={"User-Agent": "mlmus4-data"})
        with urllib.request.urlopen(req, timeout=120) as r:
            raw = r.read()
        digest = hashlib.sha256(raw).hexdigest()
        if name in FILES and digest != FILES[name]:
            raise RuntimeError(f"{name}: SHA-256 {digest} differs from the published file")
        target.write_bytes(raw)
    return target


def load(name: str) -> pd.DataFrame:
    """Read a data set with numeric codes (value labels dropped).

    Small integer storage types are widened to int64 (Stata computes in
    double); ``float`` columns stay as stored, as the do-files read them."""
    df = pd.read_stata(path(name), convert_categoricals=False)
    ints = df.select_dtypes("integer").columns
    df[ints] = df[ints].astype("int64")
    return df


if __name__ == "__main__":
    for f in FILES:
        print(path(f))
