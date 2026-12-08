"""Load the data of Ramírez-Hassan, *Introduction to Bayesian Econometrics:
A GUIded Toolkit using R*.

The book's applications read their data from the ``DataApp`` folder of the
author's GitHub repository https://github.com/BEsmarter-consultancy/BSTApp
(the repository of the BEsmarter GUI; ``besmarter/BSTApp`` redirects there),
and its simulation templates are in ``DataSim``. This module downloads the
files at a fixed commit (``COMMIT`` below) once into
``~/.cache/bst-data`` (override with ``BST_CACHE``).

``read("401k")`` returns one data set as a pandas DataFrame; the name is the
file name without ``.csv`` (``names()`` lists them all). The chapters read the
CSV files with R's ``read.csv``; ``read`` uses ``pandas.read_csv`` with its
defaults, which gives the same columns (an unnamed first column is called
``Unnamed: 0`` here and ``X`` in R).

``read("antioquia")`` returns the attribute table of the Antioquia
municipalities shapefile (Chapter 14); the shapes themselves are in
``path("antioquia.shp")`` and need a GIS reader such as geopandas.

``python bst_data.py`` downloads everything and lists the data sets.
"""

from __future__ import annotations

import os
import struct
import time
import urllib.request
from pathlib import Path

import pandas as pd

REPO = "BEsmarter-consultancy/BSTApp"
COMMIT = "349106c1dbb2209372320fe14adfdac7ef3fcb04"   # master, 2026-04-21
BASE = f"https://raw.githubusercontent.com/{REPO}/{COMMIT}/"
CACHE = Path(os.environ.get("BST_CACHE") or Path.home() / ".cache" / "bst-data")

# Real data used in the book's applications (Table A.4 of the book)
DATA_APP = [
    "10ExportDiversificationHHI", "11ExportDiversificationHHI", "12ExportDiversificationHHIInstr",
    "13InternetMed", "14ValueFootballPlayers", "15Fertil2", "16INTDEF", "17ExcRate",
    "18USAfiscal", "19ExchangeRateCOPUSD", "1ValueFootballPlayers", "2HealthMed", "3Fishing",
    "401k", "4Institutions", "5Institutions", "6Institutions", "7HealthMed", "8PublicCap",
    "9VisitDoc", "Conflict", "DataOddsLIVvsMAN", "ExchangeRate", "MarijuanaColombia",
    "MiningDataCarlin", "Utilities", "UtilitiesSURapp",
]
# Simulated templates for the GUI (Table A.2 of the book)
DATA_SIM = [
    "110SimBootstrapmodel", "11SimNormalmodel", "12SimLogitmodel", "13SimProbitmodel",
    "14SimMultProbmodel", "15SimMultLogitmodel", "16SimOrderedProbitmodel", "17SimNegBinmodel",
    "18SimTobitmodel", "19SimQuantilemodel", "21SimMultivariate", "22SimSUR", "23SimIV",
    "24SimMultProbit", "31SimDynamicLinearModel", "32SimARMAmodels",
    "33SimStochasticVolatility", "34SimVARmodels", "41SimLogitudinalNormal",
    "42SimLogitudinalLogit", "43SimLogitudinalPoisson", "511SimNormalBMA", "512SimNormalBMA",
    "513SimNormalBMAivYXW", "513SimNormalBMAivZ", "514SimDynamicBMA", "514SimModels",
    "52SimLogitBMA", "53SimGammaBMA", "54SimPoissonBMA",
]
ANTIOQUIA = ["antioquia.dbf", "antioquia.shp", "antioquia.shx", "antioquia.xls"]

FILES: dict[str, str] = {
    **{n: f"DataApp/{n}.csv" for n in DATA_APP},
    **{n: f"DataSim/{n}.csv" for n in DATA_SIM},
    **{f: f"DataApp/Antioquia/{f}" for f in ANTIOQUIA},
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
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def names() -> list[str]:
    """Names accepted by ``read``."""
    return DATA_APP + DATA_SIM + ["antioquia"]


def path(name: str) -> Path:
    """The cached file of a data set (a CSV name, or one of the Antioquia files)."""
    if name == "antioquia":
        name = "antioquia.dbf"
    rel = FILES[name]
    p = CACHE / rel
    if not p.exists():
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(BASE + rel))
    return p


def fetch_all() -> None:
    """Download every file (once)."""
    for name in FILES:
        path(name)


def _read_dbf(p: Path) -> pd.DataFrame:
    """A dBase III table (the attribute part of a shapefile)."""
    data = p.read_bytes()
    nrec, hlen, rlen = struct.unpack("<IHH", data[4:12])
    fields, pos = [], 32
    while data[pos] != 0x0D:
        name = data[pos:pos + 11].split(b"\0")[0].decode("latin-1")
        ftype, flen, fdec = chr(data[pos + 11]), data[pos + 16], data[pos + 17]
        fields.append((name, ftype, flen, fdec))
        pos += 32
    rows = []
    for i in range(nrec):
        rec = data[hlen + i * rlen: hlen + (i + 1) * rlen]
        if rec[:1] == b"*":                 # deleted record
            continue
        off, row = 1, []
        for name, ftype, flen, fdec in fields:
            raw = rec[off:off + flen].decode("latin-1").strip()
            off += flen
            if ftype in "NF":
                row.append(float(raw) if raw and raw != "*" * len(raw) else float("nan"))
            else:
                row.append(raw)
        rows.append(row)
    return pd.DataFrame(rows, columns=[f[0] for f in fields])


def read(name: str) -> pd.DataFrame:
    """One data set as a pandas DataFrame."""
    if name in ("antioquia", "antioquia.dbf"):
        return _read_dbf(path("antioquia.dbf"))
    if name not in DATA_APP and name not in DATA_SIM:
        raise KeyError(f"{name!r}: not a data set; see names()")
    return pd.read_csv(path(name))


if __name__ == "__main__":
    fetch_all()
    for n in names():
        print(f"{n:34s} {read(n).shape}")
    print(f"data in {CACHE}")
