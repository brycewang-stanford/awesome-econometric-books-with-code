"""Load the data of Wodtke and Zhou, *Causal Mediation Analysis* (Cambridge University Press, 2026).

The authors publish the data and the R and Stata code of every table and
figure in the GitHub repository causalMedAnalysis/repFiles
(https://github.com/causalMedAnalysis/repFiles). This module downloads the
Stata versions of its five data sets, at a fixed commit, once into
``~/.cache/cma-data`` (override with ``CMA_CACHE``). The repository also has
R copies (``.RData``/``.RDS``) of three of them; the authors' R and Stata
programs read the same data.

    from cma_data import read
    df = read("nlsy79BK_ed2")       # NLSY79: college, and its mediators, on depression (ch. 3-6)

``python cma_data.py`` downloads everything and lists the data sets.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import pandas as pd

COMMIT = "5bbdcc0987d33e315a2b1b4e03e2d547bea80002"
BASE = f"https://raw.githubusercontent.com/causalMedAnalysis/repFiles/{COMMIT}/data/"
CACHE = Path(os.environ.get("CMA_CACHE", Path.home() / ".cache" / "cma-data"))

# data set -> (path in the repository's data/ folder, what it is)
DATASETS = {
    "Brader_et_al2008": ("Brader_et_al2008/Brader_et_al2008.dta",
                         "Ch. 5: Brader, Valentino and Suhay (2008), issue framing and immigration attitudes"),
    "Jobs-NoMiss-Binary": ("JOBSII/Jobs-NoMiss-Binary.dta",
                           "Ch. 3: JOBS II job-search experiment (complete cases, binary version)"),
    "nlsy79BK_ed2": ("NLSY79/nlsy79BK_ed2.dta",
                     "Ch. 3-6: NLSY79, college attendance, unemployment, income and CES-D scores"),
    "tatar": ("Tatar/tatar.dta", "Ch. 6: Crimean Tatars, ancestors' victimization and regime support (Lupu and Peisakhin)"),
    "plowUse": ("plowUse/plowUse.dta", "Ch. 4: countries, historical plough use and women's work (Alesina, Giuliano and Nunn)"),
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
    p = CACHE / f"{name}.dta"
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(BASE + DATASETS[name][0]))
    return p


def fetch_all() -> None:
    """Download every data set (once)."""
    for name in DATASETS:
        path(name)


def read(name: str) -> pd.DataFrame:
    """A data set as Stata's ``use`` reads it (value labels not applied)."""
    return pd.read_stata(path(name), convert_categoricals=False)


if __name__ == "__main__":
    fetch_all()
    for n in names():
        d = read(n)
        print(f"{n:20s} {d.shape[0]:>7d} x {d.shape[1]:<3d} {DATASETS[n][1]}")
    print(f"data in {CACHE}")
