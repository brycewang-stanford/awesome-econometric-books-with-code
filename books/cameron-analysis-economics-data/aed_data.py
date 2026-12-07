"""Load the data of A. Colin Cameron, *Analysis of Economics Data: An
Introduction to Econometrics* (2022).

Cameron publishes the data on the book's site: the data sets of the main
text at https://cameron.econ.ucdavis.edu/aed/aeddata.html and those of the
exercises at https://cameron.econ.ucdavis.edu/aed/aedexercisesdata.html
(Stata version 12 files, plus two CSV files and a PSID extract in fixed
columns); their original sources are listed at
https://cameron.econ.ucdavis.edu/aed/aeddatasources.html. This module
downloads them once into ``~/.cache/aed-data`` (override with
``AED_CACHE``). The author's R, Stata and Gretl programs are in
``original/``.

Data sets are named by their file name without ``AED_`` and the extension,
in lower case: ``read("house")`` reads ``AED_HOUSE.DTA``. Stata value labels
are not applied (``read(name, labels=True)`` applies them).
``read("psidf3050")`` reads the PSID extract ``AED_psidf3050.dat`` with the
column positions of ``AED_psidf3050.sas`` (columns ``v30001`` ... ``v32049``).

``python aed_data.py`` downloads everything and lists the data sets.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import pandas as pd

BASE = "https://cameron.econ.ucdavis.edu/aed/"
CACHE = Path(os.environ.get("AED_CACHE", Path.home() / ".cache" / "aed-data"))

# Main text, in the order of first use (aeddata.html).
MAIN = ["AED_HOUSE.DTA", "AED_EARNINGS.DTA", "AED_REALGDPPC.DTA", "AED_HEALTHCATEGORIES.DTA",
        "AED_FISHING.DTA", "AED_MONTHLYHOMESALES.DTA", "AED_COINTOSSMEANS.DTA",
        "AED_CENSUSAGEMEANS.DTA", "AED_GASPRICE.DTA", "AED_EARNINGSMALE.DTA",
        "AED_GENERATEDDATA.DTA", "AED_GENERATEDREGRESSIONS.DTA", "AED_CENSUSREGRESSIONS.DTA",
        "AED_HEALTH2009.DTA", "AED_CAPM.DTA", "AED_GDPUNEMPLOY.DTA", "AED_SP500INDEX.DTA",
        "AED_API99.DTA", "AED_COBBDOUGLAS.DTA", "AED_PHILLIPS.DTA", "AED_AUTOSMPG.DTA",
        "AED_HEALTHINSEXP.DTA", "AED_HEALTHACCESS.DTA", "AED_INCUMBENCY.DTA",
        "AED_INSTITUTIONS.DTA", "AED_psidf3050.dat", "AED_EARNINGS_COMPLETE.DTA",
        "AED_DEMOCRACY.DTA", "AED_NBA.DTA", "AED_RETURNSTOSCHOOLING.DTA", "AED_INTERESTRATES.DTA"]
# Exercises (aedexercisesdata.html).
EXERCISES = ["AED_PRICEEARNINGSRATIO.DTA", "AED_AUSREGWEALTH.DTA", "AED_STOCKINDEX.DTA",
             "AED_GDPAUSTRALIA.DTA", "AED_DIETOSS.DTA", "AED_ONETWOTHREE.DTA", "AED_TDIST4.DTA",
             "AED_TDIST25.DTA", "AED_NAEP.DTA", "AED_KNEEREPLACE.DTA", "AED_SPOTFORWARD.DTA",
             "AED_DOCTORVISITS.DTA", "AED_HOMEPRICEINDEX.DTA", "AED_ANSCOMBE.DTA",
             "AED_SALARYSAT.DTA", "AED_GALTON.CSV", "AED_HOUSE2015.DTA", "AED_HEALTH2018.DTA",
             "AED_ELECTRICITYPRICE.DTA", "AED_ADVERTISING.DTA", "AED_COVIDFALL2020.DTA",
             "AED_PHARVIS.DTA", "AED_SURVEYDATA.DTA", "AED_API2006.CSV",
             "AED_ELECTRICITYPERCAP.DTA", "AED_USMANUFACTURING.DTA"]
# The SAS input statement that describes AED_psidf3050.dat (kept with the data).
EXTRA = ["AED_psidf3050.sas"]
FILES = MAIN + EXERCISES

# Column positions of AED_psidf3050.dat, from AED_psidf3050.sas (1-based, inclusive).
PSID_COLS = {"v30001": (1, 4), "v30002": (5, 7), "v30809": (8, 9), "v30820": (10, 11),
             "v30821": (12, 17), "v30823": (18, 21), "v32000": (22, 22), "v32022": (23, 24),
             "v32049": (25, 25)}


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=600) as r:
                return r.read()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def _name(file: str) -> str:
    return file.removeprefix("AED_").rsplit(".", 1)[0].lower()


def names() -> list[str]:
    return [_name(f) for f in FILES]


def _fetch(file: str) -> Path:
    p = CACHE / file
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(BASE + file))
    return p


def fetch_all() -> None:
    """Download every data file (once)."""
    for f in FILES + EXTRA:
        _fetch(f)


def path(name: str) -> Path:
    files = {_name(f): f for f in FILES}
    key = _name(name) if name.upper().startswith("AED_") else name.lower()
    if key not in files:
        raise KeyError(f"{name}: not one of {names()}")
    return _fetch(files[key])


def read(name: str, labels: bool = False) -> pd.DataFrame:
    """A data set as a DataFrame; value labels applied only if ``labels``."""
    p = path(name)
    suffix = p.suffix.lower()
    if suffix == ".dta":
        return pd.read_stata(p, convert_categoricals=labels)
    if suffix == ".csv":
        return pd.read_csv(p)
    colspecs = [(a - 1, b) for a, b in PSID_COLS.values()]
    return pd.read_fwf(p, colspecs=colspecs, names=list(PSID_COLS), header=None)


if __name__ == "__main__":
    fetch_all()
    for n in names():
        print(f"{n:22s} {read(n).shape}")
    print(f"data in {CACHE}")
