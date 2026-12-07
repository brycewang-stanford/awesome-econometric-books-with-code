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

Files are downloaded once into ``~/.cache/ir-data`` (override with
``IR_CACHE``).

    from ir_data import read
    df = read("STAR_Imbens_Rubin_Chap9")

``python ir_data.py`` downloads everything and lists the data sets.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import pandas as pd

COMMIT = "98b8b3bef5cdeba432966a7e3ffe962ec9dd613c"
MATSUURA = (f"https://raw.githubusercontent.com/MatsuuraKentaro/reproducing_references/"
            f"{COMMIT}/Imbens_and_Rubin_2015/")
DEHEJIA = "https://users.nber.org/~rdehejia/data/"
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
    "dehejia_nsw_dw": (DEHEJIA + "nsw_dw.dta", "dehejia_nsw_dw.dta",
                       "Lalonde NSW experimental sample, Dehejia-Wahba subset (Dehejia)"),
    "dehejia_cps_controls": (DEHEJIA + "cps_controls.dta", "dehejia_cps_controls.dta",
                             "Lalonde CPS comparison group (Dehejia)"),
    "dehejia_psid_controls": (DEHEJIA + "psid_controls.dta", "dehejia_psid_controls.dta",
                              "Lalonde PSID comparison group (Dehejia)"),
}


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=600) as r:
                return r.read()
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
        p.write_bytes(_download(url))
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
