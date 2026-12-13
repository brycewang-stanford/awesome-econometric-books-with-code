"""Load data for Imbens and Rubin, *Causal Inference for Statistics, Social, and Biomedical Sciences* (Cambridge University Press, 2015).

The authors publish no data or code for the book. Two open sources are used:

1. Kentaro Matsuura's reproductions of the book's Bayesian (model-based)
   analyses, https://github.com/MatsuuraKentaro/reproducing_references
   (folder ``Imbens_and_Rubin_2015``), at a fixed commit. He typed in or
   rebuilt the data of four chapters as CSV files:
   ``nsw_dw`` (ch. 8, the NSW job-training experiment),
   ``STAR_Imbens_Rubin_Chap9`` (ch. 9, Project STAR class-size experiment,
   by school), ``CTW_Imbens_Rubin_Chap10`` (ch. 10, the Electric Company
   paired experiment) and ``flu`` (ch. 25, the influenza-vaccine
   encouragement experiment).
2. Rajeev Dehejia's copies of Lalonde's NSW data
   (https://users.nber.org/~rdehejia/nswdata2.html, licence CC BY-NC 2.0):
   the Dehejia-Wahba experimental sample (``dehejia_nsw_dw``) and the CPS and
   PSID comparison groups (``dehejia_cps_controls``, ``dehejia_psid_controls``)
   behind the book's observational Lalonde examples. The book's own extracts
   may differ from these in details (sample, variable coding).
   users.nber.org does not answer GitHub's runners, so the Wayback Machine
   copies, checked against the SHA-256 of the NBER files, are tried first.

Files are downloaded once into ``~/.cache/ir-data`` (override with
``IR_CACHE``).

    from ir_data import read
    df = read("STAR_Imbens_Rubin_Chap9")

``python ir_data.py`` downloads everything and lists the data sets.
"""

from __future__ import annotations

import gzip
import hashlib
import os
import time
import urllib.request
from pathlib import Path

import pandas as pd

COMMIT = "98b8b3bef5cdeba432966a7e3ffe962ec9dd613c"
MATSUURA = (f"https://raw.githubusercontent.com/MatsuuraKentaro/reproducing_references/"
            f"{COMMIT}/Imbens_and_Rubin_2015/")
DEHEJIA = "https://users.nber.org/~rdehejia/data/"
WAYBACK = "http://web.archive.org/web/{}id_/" + DEHEJIA
CACHE = Path(os.environ.get("IR_CACHE", Path.home() / ".cache" / "ir-data"))

# data set -> (URL, file name in the cache, what it is)
DATASETS = {
    "nsw_dw": (MATSUURA + "chap08/input/nsw_dw.csv", "nsw_dw.csv",
               "Ch. 8: NSW job-training experiment, Dehejia-Wahba sample (Matsuura)"),
    "STAR_Imbens_Rubin_Chap9": (MATSUURA + "chap09/input/STAR_Imbens_Rubin_Chap9.csv",
                                "STAR_Imbens_Rubin_Chap9.csv",
                                "Ch. 9: Project STAR, stratified by school (Matsuura)"),
    "CTW_Imbens_Rubin_Chap10": (MATSUURA + "chap10/input/CTW_Imbens_Rubin_Chap10.csv",
                                "CTW_Imbens_Rubin_Chap10.csv",
                                "Ch. 10: Electric Company paired experiment (Matsuura)"),
    "flu": (MATSUURA + "chap25/input/flu.csv", "flu.csv",
            "Ch. 25: influenza-vaccine encouragement experiment (Matsuura)"),
    "dehejia_nsw_dw": ([WAYBACK.format(20260506140343) + "nsw_dw.dta", DEHEJIA + "nsw_dw.dta"],
                       "dehejia_nsw_dw.dta",
                       "Lalonde NSW experimental sample, Dehejia-Wahba subset (Dehejia)"),
    "dehejia_cps_controls": ([WAYBACK.format(20250501192235) + "cps_controls.dta",
                              DEHEJIA + "cps_controls.dta"], "dehejia_cps_controls.dta",
                             "Lalonde CPS comparison group (Dehejia)"),
    "dehejia_psid_controls": ([WAYBACK.format(20260506130152) + "psid_controls.dta",
                               DEHEJIA + "psid_controls.dta"], "dehejia_psid_controls.dta",
                              "Lalonde PSID comparison group (Dehejia)"),
}
# data sets with more than one source: the copy must be the NBER file
SHA256 = {
    "dehejia_nsw_dw": "d1bd2680a1c6f799f1c6d2455bf29633fdf19be01cb19490621c20a560b4e072",
    "dehejia_cps_controls": "80f0123eaf723870bd060ba9f8569617a7cb519a462dc20badbfb3443cd8374b",
    "dehejia_psid_controls": "7beebae8928035d6abf662b994ce77a4fbea7ae6575037ff94e92fe099b43e14",
}


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=600) as r:
                data = r.read()
                # the Wayback Machine replays the gzip encoding NBER served
                if r.headers.get("Content-Encoding") == "gzip":
                    data = gzip.decompress(data)
                return data
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(3 ** attempt)
    raise RuntimeError("unreachable")


def names() -> list[str]:
    return list(DATASETS)


def path(name: str) -> Path:
    if name not in DATASETS:
        raise KeyError(f"unknown data set {name!r}; see names()")
    url, file, _ = DATASETS[name]
    p = CACHE / file
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        urls = url if isinstance(url, list) else [url]
        for i, u in enumerate(urls):
            last = i == len(urls) - 1
            try:
                data = _download(u, tries=4 if last else 2)
            except OSError:
                if last:
                    raise
                continue
            if name not in SHA256 or hashlib.sha256(data).hexdigest() == SHA256[name]:
                p.write_bytes(data)
                return p
        raise RuntimeError(f"{name}: no source gave the NBER file ({', '.join(urls)})")
    return p


def fetch_all() -> None:
    """Download every data set (once)."""
    for name in DATASETS:
        path(name)


def read(name: str) -> pd.DataFrame:
    p = path(name)
    if p.suffix == ".dta":
        return pd.read_stata(p, convert_categoricals=False)
    return pd.read_csv(p)


if __name__ == "__main__":
    fetch_all()
    for n in names():
        d = read(n)
        print(f"{n:26s} {d.shape[0]:>7d} x {d.shape[1]:<3d} {DATASETS[n][2]}")
    print(f"data in {CACHE}")
