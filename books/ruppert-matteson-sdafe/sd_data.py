"""Load the data of Ruppert and Matteson, *Statistics and Data Analysis for
Financial Engineering, with R Examples* (2nd ed., 2015).

The authors publish every data set of the book as one zip file on the book's
page (https://people.orie.cornell.edu/davidr/SDAFE2/datasets.zip), including
CSV copies of the data the scripts load from R packages (``Ecdat``,
``evir``, ``AER``). This module downloads the zip once into
``~/.cache/sdafe-data`` (override with ``SDAFE_CACHE``) and unpacks it into
``<cache>/datasets``.

``read("Capm")`` reads ``Capm.csv`` (or ``.txt``) the way the R scripts read
it. The do-files read the same data as CSV: ``python sd_data.py`` writes
``<cache>/csv/<name>.csv`` (17 significant digits, so Stata reads exactly the
numbers Python reads). Run it once before the do-files.
"""

from __future__ import annotations

import io
import os
import time
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd

# The Cornell server's certificate chain is incomplete (Python refuses it), so
# the zip comes from a fixed Wayback Machine snapshot of the same file; its
# SHA-256 is checked, and the authors' URL is the fallback.
URLS = ["https://web.archive.org/web/20160617182025id_/https://people.orie.cornell.edu/davidr/SDAFE2/datasets.zip",
        "https://people.orie.cornell.edu/davidr/SDAFE2/datasets.zip"]
SHA256 = "d776f7d19027db239b2578063eb3cc1c46c2c6c6690378e56e37b0b89e842439"
CACHE = Path(os.environ.get("SDAFE_CACHE", Path.home() / ".cache" / "sdafe-data"))
RAW = CACHE / "datasets"
CSV = CACHE / "csv"
SIM = CACHE / "sim"

# file name -> how R reads it
WHITESPACE = {"WeekInt.txt", "bondprices.txt", "DefaultData.txt", "strips_dec95.txt",
              "treasury_yields.txt", "FamaFrench_mon_69_98.txt", "FamaFrenchDaily.txt",
              "yields.txt", "countries.txt"}
TAB = {"CokePepsi.csv"}
NOHEADER = {"GPRO.csv"}

NAMES = ["Stock_Bond.csv", "WeekInt.txt", "Capm.csv", "nelsonplosser.csv", "USMacroG.csv",
         "CPS1988.csv", "bondprices.txt", "DefaultData.txt", "strips_dec95.txt",
         "CreditCard.csv", "HousePrices.csv", "Irates.csv", "Mishkin.csv", "bmw.csv",
         "CPI.dat.csv", "IP.dat.csv", "TbGdpPi.csv", "Hstarts.csv", "Icecream.csv",
         "treasury_yields.txt", "midcapD.csv", "mk.zero2.csv", "CokePepsi.csv",
         "Stock_FX_Bond.csv", "capm2.csv", "Stock_Bond_2004_to_2006.csv", "equityFunds.csv",
         "DowJones30.csv", "berndtInvest.csv", "FamaFrench_mon_69_98.txt", "CRSPmon.csv",
         "CRSPday.csv", "SP500.csv", "EuStockMarkets.csv", "ford.csv", "Garch.csv",
         "GPRO.csv", "AirPassengers.csv", "Earnings.csv", "FlowData.csv"]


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


def fetch() -> Path:
    """Download and unpack the data once; return the folder of the files."""
    if not (RAW / "Capm.csv").exists():
        RAW.mkdir(parents=True, exist_ok=True)
        import hashlib
        for url in URLS:
            try:
                raw = _download(url)
            except OSError:
                continue
            if hashlib.sha256(raw).hexdigest() == SHA256:
                break
        else:
            raise RuntimeError("could not download the SDAFE2 data")
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            for m in z.infolist():
                if m.is_dir():
                    continue
                (RAW / Path(m.filename).name).write_bytes(z.read(m))
    return RAW


def _file(name: str) -> str:
    for cand in (name, name + ".csv", name + ".txt"):
        if (fetch() / cand).exists():
            return cand
    raise FileNotFoundError(name)


def read(name: str) -> pd.DataFrame:
    """One data set as R's ``read.csv`` / ``read.table(header=TRUE)`` gives it."""
    f = _file(name)
    path = RAW / f
    if f in WHITESPACE:
        return pd.read_csv(path, sep=r"\s+", na_values=["NA"])
    if f in TAB:
        return pd.read_csv(path, sep="\t")
    if f in NOHEADER:
        return pd.read_csv(path, header=None, names=["V1"])
    return pd.read_csv(path, na_values=["NA", "#N/A"])


def stata_name(col: str) -> str:
    """The variable name the CSV export gives a column (Stata-legal)."""
    import re
    s = re.sub(r"[^A-Za-z0-9_]", "_", str(col))
    if not re.match(r"[A-Za-z_]", s):
        s = "v" + s
    return s[:32]


def frame(name: str) -> pd.DataFrame:
    """``read(name)`` with the column names of the CSV copy (the Stata names)."""
    df = read(name).copy()
    df.columns = [stata_name(c) for c in df.columns]
    return df


def export_csv() -> None:
    """Write every data set the do-files read as a clean CSV for Stata."""
    CSV.mkdir(parents=True, exist_ok=True)
    for f in NAMES:
        df = read(f).copy()
        df.columns = [stata_name(c) for c in df.columns]
        df.to_csv(CSV / (Path(f).stem.replace(".", "_") + ".csv"), index=False,
                  float_format="%.17g")


if __name__ == "__main__":
    export_csv()
    print(f"data in {RAW}, CSV copies in {CSV}")
