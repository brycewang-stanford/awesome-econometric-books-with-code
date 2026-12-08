"""Load the data of Baltagi, *Econometric Analysis of Panel Data* (6th ed., 2021).

Springer publishes the book's six data sets in one zip,
https://extras.springer.com/downloads/sgw-extras/2021/978-3-030-53953-5 ,
but as Word (.doc) and Excel 97 (.xls) files, and the site answers scripts
with a browser check, so this module does not use it. The R package plm
(CRAN, GPL >= 2) ships the same six data sets with Baltagi's variable
names; ``read`` takes them from plm's GitHub mirror at release 2.6-7
(``data/<Name>.rda``, read with ``rdata``). They are downloaded once into
``~/.cache/baltagi-data`` (override with ``BALTAGI_CACHE``).

    from bal_data import read, names
    df = read("grunfeld")      # Grunfeld investment data, 10 firms 1935-1954

Four tables of Negash's companion use data that are not among the six:
``read`` also returns them from other open copies.

- ``crime``: Cornwell and Trumbull's North Carolina crime panel (Tables
  7.2-7.3) as Wooldridge's ``crime4`` (the ``cornwell.raw`` Negash reads),
  from the ``wooldridge`` package;
- ``wagepan``: Vella and Verbeek's union panel (Table 11.3) as Wooldridge's
  ``wagepan`` (the source of Negash's ``jmw-data/union``), from the
  ``wooldridge`` package;
- ``patents``: Hall, Griliches and Hausman's patents and R&D panel (Tables
  10.1-10.4, Negash's ``patentdata.asc``) as ``racd09data.dta`` from the
  zip of Cameron and Trivedi's *Regression Analysis of Count Data*,
  https://cameron.econ.ucdavis.edu/racd2/racd2_june072013.zip (0.9 MB).

The variables the chapters use are built by the functions below the
loaders (``wages``, ``productivity``, ``cigarettes``, ``union``, ...), so
that the chapter scripts and the Stata reference runs read the same
numbers: ``python bal_data.py`` downloads everything and writes CSV copies
of the analysis files into ``~/.cache/baltagi-data/csv`` for the do-files
in ``stata/``.
"""

from __future__ import annotations

import os
import time
import urllib.request
import warnings
from pathlib import Path

import io
import zipfile

import numpy as np
import pandas as pd
import rdata

PLM = "https://raw.githubusercontent.com/cran/plm/2.6-7/data/"
CACHE = Path(os.environ.get("BALTAGI_CACHE") or Path.home() / ".cache" / "baltagi-data")

# data set -> object in plm
DATASETS = {
    "grunfeld": "Grunfeld",
    "gasoline": "Gasoline",
    "produc": "Produc",
    "wages": "Wages",
    "cigar": "Cigar",
    "hedonic": "Hedonic",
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


RACD_ZIP = "https://cameron.econ.ucdavis.edu/racd2/racd2_june072013.zip"
EXTRA = {"crime": "wooldridge crime4", "wagepan": "wooldridge wagepan",
         "patents": "racd09data.dta in Cameron and Trivedi's zip"}


def names() -> list[str]:
    return list(DATASETS) + list(EXTRA)


def path(name: str) -> Path:
    """plm's .rda file of data set ``name``, downloaded on first use."""
    obj = DATASETS[name]
    p = CACHE / "plm" / f"{obj}.rda"
    if not p.exists():
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(PLM + f"{obj}.rda"))
    return p


def _patents_path() -> Path:
    p = CACHE / "racd" / "racd09data.dta"
    if not p.exists():
        p.parent.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(io.BytesIO(_download(RACD_ZIP))) as z:
            member = next(i for i in z.namelist() if i.endswith("racd09data.dta"))
            p.write_bytes(z.read(member))
    return p


def fetch_all() -> None:
    for name in DATASETS:
        path(name)
    _patents_path()


def read(name: str) -> pd.DataFrame:
    """Data set ``name`` as plm ships it (factors become categoricals),
    or one of the extra data sets (``crime``, ``wagepan``, ``patents``)."""
    if name in ("crime", "wagepan"):
        import wooldridge
        return wooldridge.data({"crime": "crime4", "wagepan": "wagepan"}[name])
    if name == "patents":
        return pd.read_stata(_patents_path())
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")     # "Unknown encoding. Assumed ASCII."
        d = rdata.read_rda(path(name))[DATASETS[name]]
    d.columns = [str(c) for c in d.columns]
    return d.reset_index(drop=True)


# ---------------------------------------------------------------------------
# The analysis files of the chapters (the variables Negash's do-file builds)


def _yes(s: pd.Series) -> pd.Series:
    return (s.astype(str) == "yes").astype(int)


def grunfeld() -> pd.DataFrame:
    """Grunfeld: firm, year, invest, value, cap (Negash's names)."""
    d = read("grunfeld").rename(columns={"inv": "invest", "capital": "cap"})
    return d.astype({"firm": int, "year": int})


def gasoline() -> pd.DataFrame:
    """Gasoline demand with ``country2`` = 1..18 (Stata's ``encode`` order)."""
    d = read("gasoline")
    d["country2"] = d["country"].cat.codes.astype(int) + 1
    d["country"] = d["country"].astype(str)
    return d.astype({"year": int})


def produc() -> pd.DataFrame:
    """Munnell's public capital data in logs (Table 2.6): lny = ln gsp,
    lnk1 = ln public capital, lnk2 = ln private capital, lnl = ln employment,
    u = unemployment rate; ``statenum`` 1..48 in alphabetical order."""
    d = read("produc")
    out = pd.DataFrame({
        "statenum": d["state"].cat.codes.astype(int) + 1,
        "year": d["year"].astype(int),
        "region": d["region"].astype(int),
        "lny": np.log(d["gsp"].astype(float)),
        "lnk1": np.log(d["pcap"]),
        "lnk2": np.log(d["pc"]),
        "lnl": np.log(d["emp"]),
        "u": d["unemp"],
    })
    return out


def productivity() -> pd.DataFrame:
    """The nested public capital file of Table 9.5: logs of gsp, private
    capital, employment, highways, water and other (utility) public capital,
    and the unemployment rate, with region and state."""
    d = read("produc")
    return pd.DataFrame({
        "state": d["state"].cat.codes.astype(int) + 1,
        "year": d["year"].astype(int),
        "region": d["region"].astype(int),
        "gsp": np.log(d["gsp"].astype(float)),
        "private": np.log(d["pc"]),
        "emp": np.log(d["emp"]),
        "hwy": np.log(d["hwy"]),
        "water": np.log(d["water"]),
        "other": np.log(d["util"]),
        "unemp": d["unemp"],
    })


def wages() -> pd.DataFrame:
    """Cornwell and Rupert's PSID panel (Tables 7.5-7.7) with Negash's names:
    595 people (``id``) x 7 years (``year`` 1976-1982), ``exp2`` = exper^2."""
    d = read("wages")
    n = len(d)
    out = pd.DataFrame({
        "id": np.arange(n) // 7 + 1,
        "year": 1976 + np.arange(n) % 7,
        "lwage": d["lwage"],
        "occ": _yes(d["bluecol"]),
        "south": _yes(d["south"]),
        "smsa": _yes(d["smsa"]),
        "ind": d["ind"].astype(int),
        "exper": d["exp"].astype(int),
        "wks": d["wks"].astype(int),
        "ms": _yes(d["married"]),
        "union": _yes(d["union"]),
        "fem": (d["sex"].astype(str) == "female").astype(int),
        "blk": _yes(d["black"]),
        "ed": d["ed"].astype(int),
    })
    out["exp2"] = out["exper"] ** 2
    return out


def cigarettes() -> pd.DataFrame:
    """Baltagi's cigarette demand panel (Tables 8.2-8.5): ``lnc`` = ln sales
    per head, ``lnrp`` / ``lnrpn`` / ``lnrdi`` = ln real price, real minimum
    price in neighbouring states and real disposable income per head
    (deflated by the CPI, 1983 = 100), and the year dummies dum1-dum30
    (1963-1992)."""
    d = read("cigar")
    out = pd.DataFrame({
        "state": d["state"].astype(int),
        "yr": d["year"].astype(int),
        "lnc": np.log(d["sales"]),
        "lnrp": np.log(100 * d["price"] / d["cpi"]),
        "lnrpn": np.log(100 * d["pimin"] / d["cpi"]),
        "lnrdi": np.log(100 * d["ndi"] / d["cpi"]),
    })
    for k, y in enumerate(range(63, 93), start=1):
        out[f"dum{k}"] = (out["yr"] == y).astype(int)
    return out


def hedonic() -> pd.DataFrame:
    """Harrison and Rubinfeld's Boston data (Table 9.2) with Negash's names:
    506 tracts in 92 towns (``townid``)."""
    d = read("hedonic")
    return pd.DataFrame({
        "townid": d["townid"].astype(int),
        "mv": d["mv"], "crim": d["crim"], "zn": d["zn"], "indus": d["indus"],
        "chas": _yes(d["chas"]), "nox": d["nox"], "rm": d["rm"], "age": d["age"],
        "dis": d["dis"], "rad": d["rad"], "tax": d["tax"].astype(float),
        "pt": d["ptratio"], "b": d["blacks"], "lst": d["lstat"],
    })


def crime() -> pd.DataFrame:
    """Cornwell and Trumbull's crime panel (Wooldridge's crime4)."""
    return read("crime").astype({"county": int, "year": int})


def patents() -> pd.DataFrame:
    """Hall, Griliches and Hausman's patents and R&D (346 firms x 5 years)."""
    d = read("patents")
    keep = ["OBSNO", "YEAR", "SCISECT", "LOGK", "PAT", "LOGR", "LOGR1", "LOGR2",
            "LOGR3", "LOGR4", "LOGR5", "dyear2", "dyear3", "dyear4", "dyear5"]
    d = d[keep].copy()
    return d.astype({"OBSNO": int, "YEAR": int, "PAT": int})


def union() -> pd.DataFrame:
    """Vella and Verbeek's union panel as Wooldridge builds it for the
    dynamic random-effects probit (Table 11.3): 545 men, 1981-1987, with the
    lagged union status ``union_1``, the initial status ``union80`` and the
    marital status of every year ``marr81``-``marr87`` (Wooldridge's
    correction for the initial condition)."""
    d = read("wagepan").sort_values(["nr", "year"]).reset_index(drop=True)
    d["union_1"] = d.groupby("nr")["union"].shift(1)
    d["union80"] = d.groupby("nr")["union"].transform(lambda s: s.iloc[0])
    wide = d.pivot(index="nr", columns="year", values="married")
    for y in range(1981, 1988):
        d[f"marr{y - 1900}"] = d["nr"].map(wide[y])
    d = d[d["year"] >= 1981]
    cols = ["nr", "year", "union", "married", "union_1", "union80"] + \
        [f"marr{y}" for y in range(81, 88)] + [f"d8{k}" for k in range(1, 8)]
    return d[cols].astype(int).reset_index(drop=True)


ANALYSIS = {"grunfeld": grunfeld, "gasoline": gasoline, "produc": produc,
            "productivity": productivity, "wages": wages, "cigarettes": cigarettes,
            "hedonic": hedonic, "crime": crime, "patents": patents, "union": union}


def write_csv() -> Path:
    """Write the analysis files as CSV for the Stata reference runs."""
    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    for name, f in ANALYSIS.items():
        f().to_csv(out / f"{name}.csv", index=False, float_format="%.17g")
    return out


if __name__ == "__main__":
    fetch_all()
    for name in names():
        d = read(name)
        print(f"{name:10s} {d.shape[0]:6d} x {d.shape[1]:3d}")
    print(f"data in {CACHE}; CSV copies for Stata in {write_csv()}")
