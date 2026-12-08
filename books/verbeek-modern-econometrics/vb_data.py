"""Load the data of Verbeek, *A Guide to Modern Econometrics*.

The data of the 5th edition (2017) sit behind a password on Wiley's
instructor site and are not used here. Wiley still serves the data of the
2nd edition (2004) openly on its legacy companion page,
https://www.wiley.com/legacy/wileychi/verbeek2ed/datasets.html : one zip per
data set (Stata .dta, text, EViews), 27 zips with 25 distinct data sets
(``ppp`` and ``income`` are listed in Chapters 8 and 9; the files are the
same). Most examples of later editions use these same data sets; the data
sets the 5th edition added or updated are not here (see the README).

The zips are downloaded once into ``~/.cache/verbeek-data`` (override with
``VERBEEK_CACHE``) and kept as downloaded; ``read`` takes the Stata file
out of the zip.

    from vb_data import read, names
    df = read("wages1")        # Chapter 2, wages in the USA
    names()                    # every data set

``python vb_data.py`` downloads everything, lists the data sets and puts a
copy of each Stata file in ``~/.cache/verbeek-data/dta`` for the Stata
reference runs in ``stata/``.
"""

from __future__ import annotations

import io
import os
import time
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd

BASE = "https://www.wiley.com/legacy/wileychi/verbeek2ed/supp/"
CACHE = Path(os.environ.get("VERBEEK_CACHE") or Path.home() / ".cache" / "verbeek-data")

# data set -> (chapter of the 2nd edition, zip on Wiley's page; "cahpter_2" is Wiley's spelling)
DATASETS = {
    "wages1": (2, "cahpter_2/wages_in_the_USA.zip"),
    "capm2": (2, "cahpter_2/CAPM-industry_returns.zip"),
    "assets2": (2, "cahpter_2/asset_pricing.zip"),
    "housing": (3, "chapter_3/house_prices_in_Canada.zip"),
    "bwages": (3, "chapter_3/wages_in_Belgium.zip"),
    "clothing": (3, "chapter_3/fashion_stores.zip"),
    "labour2": (4, "chapter_4/labour_demand.zip"),
    "icecream": (4, "chapter_4/icecream_consumption.zip"),
    "forward2c": (4, "chapter_4/foreign_exchange_markets.zip"),
    "airq": (4, "chapter_4/air_quality.zip"),
    "schooling": (5, "chapter_5/returns_to_schooling.zip"),
    "pricing": (5, "chapter_5/intertemporal_asset_pricing.zip"),
    "benefits": (7, "chapter_7/unemployment_benefits.zip"),
    "wtp": (7, "chapter_7/willingness_to_pay.zip"),
    "patents": (7, "chapter_7/patents_and_R_and_D_expenditures.zip"),
    "tobacco": (7, "chapter_7/expenditures_on_alcohol_and_tobacco.zip"),
    "pe": (8, "chapter_8/price-earnings_ratio.zip"),
    "ppp": (8, "chapter_8/purchasing_power_parity.zip"),
    "irates": (8, "chapter_8/term_structure_of_interest_rates.zip"),
    "garch": (8, "chapter_8/daily_exchange_rates.zip"),
    "sp500": (8, "chapter_8/daily_returns.zip"),
    "income": (8, "chapter_8/quarterly_income.zip"),
    "spurious": (9, "chapter_9/spurious_regression_data.zip"),
    "money": (9, "chapter_9/money_demand_and_inflation.zip"),
    "males": (10, "chapter_10/NLS_individual_male_wages.zip"),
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


def names() -> list[str]:
    return list(DATASETS)


def path(name: str) -> Path:
    """The cached zip of data set ``name``, downloaded on first use."""
    _, rel = DATASETS[name]
    p = CACHE / rel.replace("/", "_")
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(BASE + rel))
    return p


def fetch_all() -> None:
    for name in names():
        path(name)


def stata_copies() -> Path:
    """Unzip the Stata file of every data set into ``CACHE/dta`` (for the do-files)."""
    out = CACHE / "dta"
    out.mkdir(parents=True, exist_ok=True)
    for name in names():
        with zipfile.ZipFile(path(name)) as z:
            (out / f"{name}.dta").write_bytes(z.read(f"{name}.dta"))
    return out


def read(name: str) -> pd.DataFrame:
    """Data set ``name`` from its Stata file.

    Stata ``float`` columns come back as float64 (the same values), so that
    variables derived from them are computed in double precision, as Stata's
    ``generate double`` does.
    """
    with zipfile.ZipFile(path(name)) as z:
        d = pd.read_stata(io.BytesIO(z.read(f"{name}.dta")))
    f32 = d.select_dtypes("float32").columns
    d[f32] = d[f32].astype("float64")
    return d


if __name__ == "__main__":
    fetch_all()
    for name in names():
        d = read(name)
        print(f"ch{DATASETS[name][0]:<3d} {name:10s} {d.shape[0]:6d} x {d.shape[1]:3d}")
    print(f"data in {CACHE}; Stata copies in {stata_copies()}")
