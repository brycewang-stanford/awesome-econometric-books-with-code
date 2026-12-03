"""Load the data of Imai, *Quantitative Social Science: An Introduction*.

The book's code and data are in the author's repository
https://github.com/kosukeimai/qss, one folder per chapter (``INTRO``,
``CAUSALITY``, ``MEASUREMENT``, ``PREDICTION``, ``DISCOVERY``,
``PROBABILITY``, ``UNCERTAINTY``). The files are downloaded from a fixed
commit of that repository, once, into ``~/.cache/qss-data/<CHAPTER>/``
(override the folder with ``QSS_CACHE``). ``python qss_data.py`` downloads
everything; run it once before the Stata do-files, which read the same
cache.

``qss("CAUSALITY", "resume.csv")`` returns a data frame as R's
``read.csv()`` reads it: ``NA`` is missing, every numeric column is
``float64`` (Stata evaluates expressions in double precision), text columns
stay text. ``federalist()`` returns the 85 essays of *The Federalist* as a
list of strings, in file order.

Simulations: the scripts draw their random numbers once with NumPy and write
them to ``<cache>/sim/``; the do-files read those draws, so both programs
use the same numbers. Run a chapter script before its do-file.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

COMMIT = "3d6144d4c6fa29ff1fb0a7edb681490b22340bbb"
URL = f"https://raw.githubusercontent.com/kosukeimai/qss/{COMMIT}/"
CACHE = Path(os.environ.get("QSS_CACHE") or Path.home() / ".cache" / "qss-data")
SIM = CACHE / "sim"

FILES = {
    "INTRO": ["UNpop.csv", "Kenya.csv", "Sweden.csv", "World.csv", "turnout.csv"],
    "CAUSALITY": ["resume.csv", "social.csv", "minwage.csv", "STAR.csv", "gay.csv", "leaders.csv"],
    "MEASUREMENT": ["afghan.csv", "afghan-village.csv", "congress.csv", "USGini.csv",
                    "gayreshaped.csv", "ccap2012.csv", "unvoting.csv", "vignettes.csv"],
    "PREDICTION": ["pres08.csv", "polls08.csv", "pollsUS08.csv", "face.csv", "pres12.csv",
                   "florida.csv", "women.csv", "social.csv", "MPs.csv", "intrade08.csv",
                   "intrade12.csv", "polls12.csv", "progresa.csv", "transfer.csv"],
    "DISCOVERY": ["florentine.csv", "twitter-following.csv", "twitter-senator.csv",
                  "pres08.csv", "walmart.csv", "constitution.csv", "elections.csv",
                  "pres12.csv", "trade.csv"]
                 + [f"federalist/fp{j:02d}.txt" for j in range(1, 86)],
    "PROBABILITY": ["FLVoters.csv", "names.csv", "FLCensusVTD.csv", "pres08.csv", "intrade08.csv"],
    "UNCERTAINTY": ["pres08.csv", "polls08.csv", "STAR.csv", "resume.csv", "minwage.csv",
                    "women.csv", "MPs.csv", "chinawomen.csv", "filedrawer.csv", "nazis.csv",
                    "published.csv"],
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


def fetch(chapter: str, filename: str) -> Path:
    """Path of a data file in the cache, downloading it once."""
    path = CACHE / chapter / filename
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(path.suffix + ".part")
        tmp.write_bytes(_download(URL + chapter + "/" + filename))
        tmp.replace(path)
    return path


def qss(chapter: str, filename: str) -> pd.DataFrame:
    """A data file of the book, read as R's ``read.csv()`` reads it."""
    df = pd.read_csv(fetch(chapter, filename), na_values=["NA"], keep_default_na=False)
    for col in df.columns:
        if pd.api.types.is_numeric_dtype(df[col]) and not pd.api.types.is_bool_dtype(df[col]):
            df[col] = df[col].astype(float)
    return df


def federalist() -> list[str]:
    """The 85 essays of *The Federalist*, ``fp01.txt`` ... ``fp85.txt``."""
    return [fetch("DISCOVERY", f"federalist/fp{j:02d}.txt").read_text(encoding="latin-1")
            for j in range(1, 86)]


def sim_path(name: str) -> Path:
    """Where a script writes simulated draws for the Stata run."""
    SIM.mkdir(parents=True, exist_ok=True)
    return SIM / name


if __name__ == "__main__":
    for chapter, files in FILES.items():
        for f in files:
            fetch(chapter, f)
    print(f"data in {CACHE}")
