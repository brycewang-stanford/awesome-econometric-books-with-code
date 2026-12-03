"""Load the data of CORE Econ, *Doing Economics* (the Python walk-throughs).

The Python walk-throughs of the twelve empirical projects are Arthur
Turrell's notebooks at https://github.com/aeturrell/core_python (MIT
licence), and the data files they read are in its ``data/`` folder. The
files are downloaded from a fixed commit of that repository, once, into
``~/.cache/doing-economics`` (override the folder with ``CORE_CACHE``).
Project 1 also reads NASA's GISTEMP table of northern-hemisphere temperature
anomalies, which NASA revises every month; it is taken from the Internet
Archive's copy of 3 March 2024 (data to December 2023, as in the book).

``python ce_data.py`` downloads everything; run it once before the Stata
do-files, which read the same cache.
"""

from __future__ import annotations

import os
import time
import urllib.parse
import urllib.request
from pathlib import Path

COMMIT = "2cd19898cdfe815cda5d917074a2652b99f1c593"
URL = f"https://raw.githubusercontent.com/aeturrell/core_python/{COMMIT}/data/"
NASA = ("https://web.archive.org/web/20240303100526id_/"
        "https://data.giss.nasa.gov/gistemp/tabledata_v4/NH.Ts+dSST.csv")
CACHE = Path(os.environ.get("CORE_CACHE") or Path.home() / ".cache" / "doing-economics")

FILES = [
    "1_CO2-data.csv",
    "Public-goods-experimental-data.xlsx",
    "Dataset Project 3.xlsx",
    "public_use_weighted_prices.dta",
    "Download-GDPconstant-USD-all.xlsx",
    "2020_Statistical_Annex_Table_1.xlsx",
    "world_bank_data.csv",
    "GCIPrawdata.xlsx",
    "inequality-of-life-as-measured-by-mortality-gini-coefficient-1742-2002.csv",
    "MDG_0000000010,WHS6_101.csv",
    "gender-gap-in-primary-education.csv",
    "AMP_graph_manufacturing.csv",
    "Project-7-datafile.xlsx",
    "doing-economics-datafile-working-in-excel-project-8.xlsx",
    "doing-economics-working-in-excel-project-9-datafile.xlsx",
    "GlobalFinancialDevelopmentDatabaseJune2017.xlsx",
    "doing-economics-datafile-working-in-excel-project-11.xlsx",
    "doing-economics-project-12-datafile.xlsx",
    "datatables.csv",
    "satisfaction_datatables.csv",
]


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=120) as r:
                return r.read()
        except Exception:
            if attempt == tries - 1:
                raise
            time.sleep(3 * (attempt + 1))


def path(name: str) -> Path:
    """Local path of one data file (``"NH.Ts+dSST.csv"`` for NASA's table)."""
    target = CACHE / name
    if not target.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        url = NASA if name == "NH.Ts+dSST.csv" else URL + urllib.parse.quote(name)
        target.write_bytes(_download(url))
    return target


def fetch_all() -> None:
    for name in FILES + ["NH.Ts+dSST.csv"]:
        path(name)


if __name__ == "__main__":
    fetch_all()
    print(f"data in {CACHE}")
