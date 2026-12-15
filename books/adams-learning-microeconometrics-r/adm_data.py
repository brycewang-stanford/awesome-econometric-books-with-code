"""Load the data of Adams, *Learning Microeconometrics with R*.

The book reads its data from CSV and Stata files in the working folder. They
are downloaded once into ``~/.cache/adams-data`` (override with
``ADAMS_CACHE``) from fixed commits of public repositories:

* ``nls.csv`` (Card's NLSM extract) and ``UpdatedStateLevelData-2010.dta``
  (Donohue's right-to-carry state panel): the author's repository
  https://github.com/christopherpadams/learningmicrometrics;
* the other files of the book (HMDA, NLSY97 extracts, timber auctions,
  Card and Krueger, twins, batting averages): the data folder of the Python
  companion https://github.com/amc-econ/learning_microeconometrics_with_python;
* ``minimum wage.csv`` (Chapter 1): ``inst/extdata`` of the R package
  https://github.com/iangow/lmwr;
* ``hhpub.csv`` (Chapter 4): the household file of the 2017 National
  Household Travel Survey, https://nhts.ornl.gov (CSV zip, 84 MB). nhts.ornl.gov
  does not answer GitHub's runners, so the Wayback Machine copy is tried
  first; the household file taken from it is checked against the SHA-256 of
  the ORNL file, and ORNL stays as the fallback.

``python adm_data.py`` downloads all of them; run it once before the Stata
do-files, which read the same cache. Not public, and so not used: Dominick's
cereal data (Chapter 6), the NFL play-by-play file ``NFLQ1.csv`` (Chapter 7)
and the savings experiment of Ashraf, Karlan and Yin (Chapter 3).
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

AUTHOR = "68b2a9d78cf23d6dcf527000c66f1e9d28f1b80e"
AMC = "97c4c9f7ad22f07f9e4a2b5dd29f71bee7047c9c"
LMWR = "504c31ea18bab84cc27a3ec742f2f1054b3249d6"
NHTS = "https://nhts.ornl.gov/assets/2016/download/csv.zip"
NHTS_URLS = ["http://web.archive.org/web/20240928193757id_/" + NHTS, NHTS]
HHPUB_SHA256 = "a8e461d45e3abefd6ed1620daba947f664752ed4bbbee8413ce49d7bc80d762c"
CACHE = Path(os.environ.get("ADAMS_CACHE") or Path.home() / ".cache" / "adams-data")
SIM = CACHE / "sim"

SOURCES = {
    "nls.csv": f"https://raw.githubusercontent.com/christopherpadams/learningmicrometrics/{AUTHOR}/data/nls.csv",
    "UpdatedStateLevelData-2010.dta": f"https://raw.githubusercontent.com/christopherpadams/learningmicrometrics/{AUTHOR}/data/UpdatedStateLevelData-2010.dta",
    "minimum_wage.csv": f"https://raw.githubusercontent.com/iangow/lmwr/{LMWR}/inst/extdata/minimum_wage.csv",
}
for _f in ("hmda_aer.csv", "NLSY97_min.csv", "NLSY97_gender_book.csv", "NLSY97Panel.csv",
           "NLSY97Panel_names.csv", "auctions.csv", "cardkrueger.csv", "pubtwins.dta", "bat_ave.csv"):
    SOURCES[_f] = f"https://raw.githubusercontent.com/amc-econ/learning_microeconometrics_with_python/{AMC}/data/{_f}"


def _get(url: str) -> bytes:
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=300) as r:
                return r.read()
        except Exception:  # pragma: no cover - network hiccups
            if attempt == 3:
                raise
            time.sleep(5 * (attempt + 1))
    raise RuntimeError(url)


def path(name: str) -> Path:
    """Local path of one of the book's files, downloaded on first use."""
    CACHE.mkdir(parents=True, exist_ok=True)
    p = CACHE / name
    if p.exists():
        return p
    if name == "hhpub.csv":
        for url in NHTS_URLS:
            try:
                with zipfile.ZipFile(io.BytesIO(_get(url))) as z:
                    member = next(m for m in z.namelist() if m.lower().endswith("hhpub.csv"))
                    data = z.read(member)
            except Exception:
                if url == NHTS_URLS[-1]:
                    raise
                continue
            if hashlib.sha256(data).hexdigest() == HHPUB_SHA256:
                p.write_bytes(data)
                return p
        raise RuntimeError(f"hhpub.csv: no source gave the ORNL file ({', '.join(NHTS_URLS)})")
    p.write_bytes(_get(SOURCES[name]))
    return p


def read(name: str, **kw) -> pd.DataFrame:
    """A data file as R's ``read.csv`` / ``read.dta`` gives it."""
    p = path(name)
    if name.endswith(".dta"):
        return pd.read_stata(p, convert_categoricals=False)
    return pd.read_csv(p, **kw)


def sim(name: str, df: pd.DataFrame) -> pd.DataFrame:
    """Write simulated draws to ``<cache>/sim/<name>.csv`` for the do-files."""
    SIM.mkdir(parents=True, exist_ok=True)
    df.to_csv(SIM / f"{name}.csv", index=False, float_format="%.17g")
    return df


if __name__ == "__main__":
    for f in list(SOURCES) + ["hhpub.csv"]:
        print(f, path(f).stat().st_size)
