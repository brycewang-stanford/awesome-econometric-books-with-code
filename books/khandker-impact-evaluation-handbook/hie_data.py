"""Load the data of Khandker, Koolwal and Samad, *Handbook on Impact Evaluation* (World Bank, 2010).

The exercises of Part 2 use three household files from the Bangladesh
microcredit panel survey (1991/92 and 1998/99): ``hh_91``, ``hh_98`` and
``hh_9198`` (the two rounds merged). The World Bank's Microdata Library
publishes them as study 436,
https://microdata.worldbank.org/index.php/catalog/436, under "Direct data
access": the files are free, but the download page first asks the user to
accept the Library's terms of use (no redistribution, research use only,
citation). This module therefore does not download them. Get them yourself:

1. open https://microdata.worldbank.org/index.php/catalog/436/get-microdata,
   read and accept the terms;
2. download the data and put ``hh_91.dta``, ``hh_98.dta`` and
   ``hh_9198.dta`` into ``~/.cache/hie-data`` (or the folder named by
   ``HIE_CACHE``).

Then:

    from hie_data import read
    df = read("hh_98")

The exercise do-files themselves are open (the study's "related materials")
and are kept in ``original/``.

``python hie_data.py`` checks which of the files are in place and lists them.
"""

from __future__ import annotations

import os
from pathlib import Path

import pandas as pd

STUDY = "https://microdata.worldbank.org/index.php/catalog/436"
CACHE = Path(os.environ.get("HIE_CACHE", Path.home() / ".cache" / "hie-data"))

DATASETS = {
    "hh_91": "Bangladesh household survey, 1991/92 round",
    "hh_98": "Bangladesh household survey, 1998/99 round",
    "hh_9198": "Both rounds as a panel (used by dd.do)",
}

HOWTO = (f"The data of this book are not downloaded automatically: accept the World Bank "
         f"Microdata Library's terms at {STUDY}/get-microdata, download the study's files and "
         f"put hh_91.dta, hh_98.dta and hh_9198.dta into {CACHE} (or set HIE_CACHE).")


def names() -> list[str]:
    return list(DATASETS)


def missing() -> list[str]:
    return [n for n in DATASETS if not (CACHE / f"{n}.dta").exists()]


def fetch_all() -> None:
    """Nothing to download: check that the files are in place."""
    if missing():
        raise FileNotFoundError(f"missing {', '.join(missing())}. {HOWTO}")


def path(name: str) -> Path:
    if name not in DATASETS:
        raise KeyError(f"unknown data set {name!r}; see names()")
    p = CACHE / f"{name}.dta"
    if not p.exists():
        raise FileNotFoundError(f"{p} not found. {HOWTO}")
    return p


def read(name: str) -> pd.DataFrame:
    """A data set as Stata's ``use`` reads it (value labels not applied)."""
    return pd.read_stata(path(name), convert_categoricals=False)


if __name__ == "__main__":
    for n in names():
        if (CACHE / f"{n}.dta").exists():
            d = read(n)
            print(f"{n:8s} {d.shape[0]:>7d} x {d.shape[1]:<3d} {DATASETS[n]}")
        else:
            print(f"{n:8s} missing          {DATASETS[n]}")
    if missing():
        print(HOWTO)
    else:
        print(f"data in {CACHE}")
