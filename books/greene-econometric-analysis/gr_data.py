"""Load the data of Greene, *Econometric Analysis* (8th ed., 2018).

Greene publishes the data tables of the 7th and 8th editions as CSV files on
his NYU Stern page, https://pages.stern.nyu.edu/~wgreene/Text/Edition7/tablelist8new.htm
(``TableF4-1.csv`` and so on; the page also describes every variable). The
page sends four tables elsewhere, and this module follows its links:

- F3.2 (Koop and Tobias 2004, NLSY wages) and F7.1 (Riphahn, Wambach and
  Million 2003, German health care) come from the Journal of Applied
  Econometrics data archive at Queen's University;
- F9.2 (Baltagi and Griffin OECD gasoline) and F10.1 (Munnell public
  capital) come from Wiley's companion page for Baltagi's *Econometric
  Analysis of Panel Data* (``Gasoline.dat``, ``PRODUC.prn``).

F15.1 (Bertschek and Lechner) is proprietary and not published.

The files are downloaded once into ``~/.cache/greene-data`` (override with
``GREENE_CACHE``) and kept as downloaded.

    from gr_data import read
    df = read("F4.1")          # Monet paintings
    names()                    # every table: "F1.1", ..., "F21.1", "C.1"

``read`` strips the blanks Greene's CSV headers carry and keeps his
variable names (upper case). F3.2 is returned as one panel: the time-varying
file with the time-invariant columns merged on the person id, as the table
on Greene's page describes it. F7.1 adds the two columns Greene's version
has and the JAE file does not: ``NUMOBS`` (rows per person) and ``NEWHSAT``
(``HSAT`` with the 40 values between 6 and 7 set to 7).

``python gr_data.py`` downloads everything, lists the tables and writes a
CSV copy of each (as ``read`` returns it) to ``csv/`` in the cache, named
``F4_1.csv`` and so on, for the Stata reference runs in ``stata/``.
"""

from __future__ import annotations

import io
import os
import time
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

GREENE = "https://pages.stern.nyu.edu/~wgreene/Text/Edition7/"
JAE = "http://qed.econ.queensu.ca/jae/"
WILEY = "https://www.wiley.com/legacy/wileychi/baltagi/supp/"
CACHE = Path(os.environ.get("GREENE_CACHE") or Path.home() / ".cache" / "greene-data")

# Tables Greene serves himself as CSV: name -> file
CSV_TABLES = {
    name: f"Table{name.replace('.', '-')}.csv" if name != "C.1" else "TableFC-1.csv"
    for name in [
        "F1.1", "F2.1", "F2.2", "F3.1", "F4.1", "F4.2", "F4.3", "F4.4", "F4.5",
        "F5.1", "F5.2", "F5.3", "F6.1", "F6.2", "F6.3", "F6.4", "F6.5", "F7.2",
        "F7.3", "F8.1", "F9.1", "F10.2", "F10.3", "F10.4", "F13.1", "F14.1",
        "F14.2", "F17.1", "F17.2", "F18.1", "F18.2", "F18.3", "F18.4", "F19.1",
        "F19.2", "F19.3", "F20.1", "F21.1", "C.1",
    ]
}

# Tables whose data Greene's page links to elsewhere: name -> (url, cached file)
EXTERNAL = {
    "F3.2": (JAE + "2004-v19.7/koop-tobias/kt-data.zip", "kt-data.zip"),
    "F7.1": (JAE + "2003-v18.4/riphahn-wambach-million/rwm-data.zip", "rwm-data.zip"),
    "F9.2": (WILEY + "Gasoline.dat", "Gasoline.dat"),
    "F10.1": (WILEY + "PRODUC.prn", "PRODUC.prn"),
}

KT_VAR = ["PERSONID", "EDUC", "LOGWAGE", "POTEXPER", "TIMETRND"]
KT_INVAR = ["ABILITY", "MOTHERED", "FATHERED", "BRKNHOME", "SIBLINGS"]
RWM = ["ID", "FEMALE", "YEAR", "AGE", "HSAT", "HANDDUM", "HANDPER", "HHNINC", "HHKIDS",
       "EDUC", "MARRIED", "HAUPTS", "REALS", "FACHHS", "ABITUR", "UNIV", "WORKING",
       "BLUEC", "WHITEC", "SELF", "BEAMT", "DOCVIS", "HOSPVIS", "PUBLIC", "ADDON"]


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
    """Every table, in the book's order."""
    key = lambda n: (n[0] != "F", [int(p) if p.isdigit() else 0 for p in n.lstrip("FC").split(".")])
    return sorted([*CSV_TABLES, *EXTERNAL], key=key)


def _source(name: str) -> tuple[str, str]:
    if name in CSV_TABLES:
        return GREENE + CSV_TABLES[name], CSV_TABLES[name]
    if name in EXTERNAL:
        return EXTERNAL[name]
    raise KeyError(f"{name!r} is not one of Greene's tables (F15.1 is proprietary)")


def path(name: str) -> Path:
    """The cached file of table ``name``, downloaded on first use."""
    url, file = _source(name)
    p = CACHE / file
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(url))
    return p


def fetch_all() -> None:
    for name in names():
        path(name)


def _zip_member(p: Path, member: str) -> str:
    with zipfile.ZipFile(p) as z:
        return z.read(member).decode("latin-1")


def read(name: str) -> pd.DataFrame:
    """Table ``name`` as a DataFrame, with Greene's variable names."""
    p = path(name)
    if name in CSV_TABLES:
        d = pd.read_csv(p, skipinitialspace=True, na_values=["."])
        d.columns = [str(c).strip() for c in d.columns]
        return d.dropna(how="all").dropna(axis=1, how="all")
    if name == "F3.2":
        var = pd.read_csv(io.StringIO(_zip_member(p, "time_var.dat")), sep=r"\s+",
                          header=None, names=KT_VAR)
        inv = pd.read_csv(io.StringIO(_zip_member(p, "time_invar.dat")), sep=r"\s+",
                          header=None, names=KT_INVAR)
        inv.insert(0, "PERSONID", np.arange(1, len(inv) + 1))
        return var.merge(inv, on="PERSONID", how="left", validate="many_to_one")
    if name == "F7.1":
        d = pd.read_csv(io.StringIO(_zip_member(p, "rwm.data")), sep=r"\s+",
                        header=None, names=RWM)
        d["NUMOBS"] = d.groupby("ID")["ID"].transform("size")
        d["NEWHSAT"] = d["HSAT"].where(~((d["HSAT"] > 6) & (d["HSAT"] < 7)), 7.0)
        return d
    if name == "F9.2":
        return pd.read_csv(p, sep=r"\s+")
    if name == "F10.1":
        # the file ends with two note lines ("PRODUC.PRN", "MODIFIED - 4/21/2001")
        d = pd.read_csv(p, sep=r"\s+")
        d = d[pd.to_numeric(d["YR"], errors="coerce").notna()].reset_index(drop=True)
        num = {c: "float64" for c in d.columns if c not in ("STATE", "ST_ABB")}
        return d.astype(num).astype({"YR": "int64"})
    raise KeyError(name)


def write_csv() -> Path:
    """Write every table to ``<cache>/csv/<name>.csv`` (``F4.1`` -> ``F4_1.csv``) for Stata."""
    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    for name in names():
        read(name).to_csv(out / f"{name.replace('.', '_')}.csv", index=False)
    return out


if __name__ == "__main__":
    fetch_all()
    for name in names():
        d = read(name)
        print(f"{name:6s} {d.shape[0]:6d} x {d.shape[1]:3d}")
    print(f"data in {CACHE}; CSV copies for Stata in {write_csv()}")
