"""Load the data of Chan, Koop, Poirier and Tobias, *Bayesian Econometric
Methods* (2nd ed., Cambridge University Press, 2019).

The authors publish the data and Matlab programs of the book's computational
exercises (Chapters 11-20) on https://web.ics.purdue.edu/~jltobias/bayesmethods.html,
one page per chapter. This module downloads the data files linked from those
pages once into ``~/.cache/bem-data`` (override with ``BEM_CACHE``).

``read(name)`` returns a pandas DataFrame, read the way the Matlab programs
read the file (``load file``: numbers in rows, ``%`` lines are comments), with
the columns named where the authors name them (a header line, the read-me of
the health data, or the comments of the program); otherwise ``v1``, ``v2``,
... . Two exceptions:

- ``growth``: ``GROWTH.DAT`` stores each of the 72 countries on 6 lines of 7
  numbers; ``read`` returns the 72 x 42 table that ``ch16q3.m`` builds, with
  the 42 variable names of the file's ``%`` lines.
- ``us_macrodata``, ``us_macrodata1``: CSV files with a header (``xlsread``
  in the programs), read with ``pandas.read_csv``.

Several chapter folders on the site carry identical copies of the same file
(``realgdp.out`` 4 times, ``nyse.txt`` twice, ``US_macrodata.csv`` 4 times,
``GROWTH.DAT`` twice); one copy is downloaded. The two ``.xls`` files of
Chapter 20 are not used by any program and are left out.

The authors' server uses a root certificate that older system trust stores
lack; the module then retries with the ``certifi`` bundle if it is installed,
and with ``curl`` (the system's trust store) as a last resort.

``python bem_data.py`` downloads everything and lists the data sets.
"""

from __future__ import annotations

import os
import re
import shutil
import ssl
import subprocess
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

BASE = "https://web.ics.purdue.edu/~jltobias/"
SE = "second_edition/"
CACHE = Path(os.environ.get("BEM_CACHE", Path.home() / ".cache" / "bem-data"))

HEALTH = ["drink_freq", "hispanic", "black", "cognitive", "education", "age", "children_before",
          "family_income", "parent_alcoholic", "months_treated", "youngest_female",
          "health_problem"]

# name -> (path under BASE, chapter, column names or None)
DATA: dict[str, tuple[str, int, list[str] | None]] = {
    "coaldata": ("coaldata.txt", 12, ["disasters"]),
    "hprice": ("HPRICE.TXT", 12, None),               # names from the file's header
    "yankees": ("YANKEES.TXT", 12, None),             # names from the file's header
    "raw_cigdata": ("raw_cigdata.txt", 12, None),
    "lightbulbdata": (SE + "Chapter12/lightbulbdata", 12, None),
    "rats": ("rats.raw.txt", 13, ["rat", "w1", "w2", "w3", "w4", "w5"]),
    "affdata2": ("AFFDATA2.txt", 14, None),
    "healthdata": ("healthdata.txt", 14, HEALTH),
    "tobit_data": ("tobit_data.txt", 14, None),
    "tradedata": ("tradedata.txt", 14, ["trade"]),
    "responses": ("responses.txt", 15, None),
    "wages": ("wages.raw", 15, ["wage"]),
    "acsdata": (SE + "Chapter15/acsdata.raw", 15, ["y", "ed"]),
    "growth": ("GROWTH.DAT", 16, None),
    "realgdp": (SE + "Chapter17/code_for_exercise_1/realgdp.out", 17, ["date", "realgdp"]),
    "uspce_2015q4": (SE + "Chapter18/code_for_exercise_1/USPCE_2015Q4.csv", 18, ["pce"]),
    "usgdp_2015q4": (SE + "Chapter18/code_for_exercise_2/USGDP_2015Q4.csv", 18, ["gdp"]),
    "freddata_q": (SE + "Chapter18/code_for_exercise_4/freddata_Q.csv", 18, None),
    "usgdp": (SE + "Chapter18/code_for_exercise_5/usgdp.txt", 18, ["gdp"]),
    "audusd": (SE + "Chapter19/code_for_exercise_1/AUDUSD.csv", 19, ["return"]),
    "uscpi_2015q4": (SE + "Chapter19/code_for_exercise_2/USCPI_2015Q4.csv", 19, ["cpi"]),
    "dff": (SE + "Chapter19/code_for_exercise_3/DFF.csv", 19, ["excel_date", "dff"]),
    "sp500": (SE + "Chapter19/code_for_exercise_3/SP500.csv", 19, ["excel_date", "sp500"]),
    "nyse": (SE + "Chapter19/code_for_exercise_4/nyse.txt", 19, ["date", "return"]),
    "us_macrodata": (SE + "Chapter20/code_for_exercise_1/US_macrodata.csv", 20, None),
    "us_macrodata1": (SE + "Chapter20/code_for_exercise_7/US_macrodata1.csv", 20, None),
}
HEADER_FILES = {"hprice", "yankees"}
CSV_FILES = {"us_macrodata", "us_macrodata1"}


def _context() -> ssl.SSLContext | None:
    """A context with Mozilla's CA bundle (certifi), if it is installed.

    The Purdue server's certificate chains to "SSL.com TLS RSA Root CA 2022",
    which older system bundles (macOS's /etc/ssl/cert.pem) do not have."""
    try:
        import certifi
    except ImportError:
        return None
    return ssl.create_default_context(cafile=certifi.where())


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    context = None
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=600, context=context) as r:
                return r.read()
        except OSError as exc:
            if "CERTIFICATE_VERIFY_FAILED" in str(exc):
                if context is None and (context := _context()) is not None:
                    continue
                if shutil.which("curl"):        # the system's own trust store
                    run = subprocess.run(["curl", "-sfL", "-A", "Mozilla/5.0", url],
                                         capture_output=True)
                    if run.returncode == 0:
                        return run.stdout
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def names() -> list[str]:
    return list(DATA)


def path(name: str) -> Path:
    rel = DATA[name][0]
    p = CACHE / rel
    if not p.exists():
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(BASE + rel))
    return p


def fetch_all() -> None:
    for name in DATA:
        path(name)


def _lines(name: str) -> list[str]:
    return path(name).read_bytes().decode("latin-1").splitlines()


def _matrix(name: str) -> np.ndarray:
    """What Matlab's ``load`` gives: a numeric matrix, ``%`` lines skipped."""
    rows = [[t for t in re.split(r"[,\s]+", s.strip()) if t] for s in _lines(name)
            if s.strip() and not s.lstrip().startswith("%")]   # "1934.5," has a trailing comma
    widths = {len(r) for r in rows}
    if len(widths) != 1:
        raise ValueError(f"{name}: rows of unequal length {sorted(widths)}")
    return np.array(rows, dtype=float)


def _comment_names(name: str) -> list[str]:
    return [s.strip().lstrip("%").strip() for s in _lines(name) if s.lstrip().startswith("%")]


def read(name: str) -> pd.DataFrame:
    if name not in DATA:
        raise KeyError(f"{name!r}: not a data set; see names()")
    if name in CSV_FILES:
        return pd.read_csv(path(name))
    x = _matrix(name)
    if name == "growth":
        # ch16q3.m: country i is lines 6(i-1)+1 ... 6i, put side by side
        x = x.reshape(-1, 6 * x.shape[1])
        cols = _comment_names(name)
        return pd.DataFrame(x, columns=cols if len(cols) == x.shape[1] else None)
    cols = DATA[name][2]
    if name in HEADER_FILES:
        cols = re.split(r"\s+", _comment_names(name)[0])
    if cols is None or len(cols) != x.shape[1]:
        cols = [f"v{j}" for j in range(1, x.shape[1] + 1)]
    return pd.DataFrame(x, columns=cols)


if __name__ == "__main__":
    fetch_all()
    for n in names():
        print(f"{n:14s} ch{DATA[n][1]}  {read(n).shape}")
    print(f"data in {CACHE}")
