"""Load the data of Paccagnini, *Macroeconometrics* (De Gruyter, 2026).

The author publishes the data of every empirical example next to the code
at https://github.com/AlessiaPaccagnini/Macroeconometrics_book. This module
downloads the files once, from a fixed commit of that repository, into
``~/.cache/paccagnini-data`` (override with ``PACCAGNINI_CACHE``), and
writes tidy CSV copies that the do-files in ``stata/`` read:

* ``qd.csv``     FRED-QD, vintage 2026-01 (``2026-01-QD.xlsx``), every column,
  one row per quarter from 1959Q1, with ``row`` = the spreadsheet row;
* ``fred3.csv``  real GDP (GDPC1), the GDP deflator (GDPDEF) and the
  quarterly average of the monthly Federal funds rate (FEDFUNDS);
* ``ffm.csv``    the monthly Federal funds rate;
* ``rr.csv``     the Romer-Romer monetary shocks, quarterly;
* ``md.csv``     FRED-MD, vintage 2025-12 (``t`` = Stata month), and
  ``md_tcode.csv`` its transformation codes, one per column after ``t``;
* ``nfci.csv``   the Chicago Fed NFCI (weekly);
* ``gvar.csv``   the simulated panel of Chapter 13;
* ``ex1.csv`` ... ``ex3.csv``  the simulated series of Chapter 1.

Run ``python pa_data.py`` once before the do-files.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

SHA = "955886402cac198e5f3bd49309ba10e48203af38"
BASE = f"https://raw.githubusercontent.com/AlessiaPaccagnini/Macroeconometrics_book/{SHA}/"
FILES = {
    "ex1_data.csv": "Chapter1/Codes_Emprical_Examples/ex1_data.csv",
    "ex2_data.csv": "Chapter1/Codes_Emprical_Examples/ex2_data.csv",
    "ex3_data.csv": "Chapter1/Codes_Emprical_Examples/ex3_data.csv",
    "2026-01-QD.xlsx": "Chapter2/Codes_Empirical_Examples/2026-01-QD.xlsx",
    "GDPC1.xlsx": "Chapter3/Codes_Figures/GDPC1.xlsx",
    "GDPDEF.xlsx": "Chapter3/Codes_Figures/GDPDEF.xlsx",
    "FEDFUNDS.xlsx": "Chapter3/Codes_Figures/FEDFUNDS.xlsx",
    "RR_monetary_shock_quarterly.xlsx": "Chapter4/Codes_Empirical_Examples/RR_monetary_shock_quarterly.xlsx",
    "2025-12-MD.csv": "Chapter8/Codes_Empirical_Examples/2025-12-MD.csv",
    "NFCI.csv": "Chapter_12/Codes_Empirical_Examples/NFCI.csv",
    "gvar_simulated_data.csv": "Chapter_13/Codes_Empirical_Examples/gvar_simulated_data.csv",
    "macro_data_1960_2019.csv": "Chapter_10/Codes_Figures/macro_data_1960_2019.csv",
}
CACHE = Path(os.environ.get("PACCAGNINI_CACHE", Path.home() / ".cache" / "paccagnini-data"))
SIM = CACHE / "sim"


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


def fetch(name: str) -> Path:
    """Path of one of the author's files in the cache, downloading it once."""
    path = CACHE / name
    if not path.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        path.write_bytes(_download(BASE + FILES[name].replace(" ", "%20")))
    return path


def sim_path(name: str) -> Path:
    SIM.mkdir(parents=True, exist_ok=True)
    return SIM / f"{name}.csv"


def ex(n: int) -> pd.DataFrame:
    """The simulated series of Chapter 1, Example ``n`` (``ex<n>_data.csv``)."""
    return pd.read_csv(fetch(f"ex{n}_data.csv"))


def qd() -> pd.DataFrame:
    """FRED-QD 2026-01: one row per quarter, 1959Q1 on (``row`` 3 of the sheet is 1959Q1).

    The spreadsheet's dates are read day-first by Excel (``1959-01-03`` is
    March 1959), so the quarter is rebuilt from the row number: ``q`` counts
    quarters since 1960Q1 as Stata's ``%tq`` does."""
    raw = pd.read_excel(fetch("2026-01-QD.xlsx"), sheet_name="in", header=None)
    names = [str(c) for c in raw.iloc[0]]
    d = raw.iloc[3:].copy()
    d.columns = names
    d = d.drop(columns="sasdate")
    d = d.apply(pd.to_numeric, errors="coerce").astype("float64")
    d.insert(0, "row", np.arange(3, 3 + len(d)))
    d.insert(1, "q", np.arange(len(d)) - 4)  # 1959q1 = -4
    return d.reset_index(drop=True)


def qd_tcodes() -> pd.Series:
    raw = pd.read_excel(fetch("2026-01-QD.xlsx"), sheet_name="in", header=None)
    return pd.Series(pd.to_numeric(raw.iloc[2, 1:]).to_numpy(), index=[str(c) for c in raw.iloc[0, 1:]])


def _fred_xlsx(name: str, sheet: str) -> pd.Series:
    d = pd.read_excel(fetch(f"{name}.xlsx"), sheet_name=sheet)
    s = pd.Series(pd.to_numeric(d.iloc[:, 1]).to_numpy(float), index=pd.to_datetime(d.iloc[:, 0]), name=name)
    return s


def fred3() -> pd.DataFrame:
    """GDPC1 and GDPDEF (quarterly) and the quarterly mean of monthly FEDFUNDS,
    one row per quarter from 1947Q1; ``q`` is the Stata quarter (1960q1 = 0)."""
    gdp = _fred_xlsx("GDPC1", "Quarterly")
    dfl = _fred_xlsx("GDPDEF", "Quarterly")
    ff = _fred_xlsx("FEDFUNDS", "Monthly")
    ffq = ff.groupby(ff.index.to_period("Q")).mean()
    d = pd.DataFrame({"GDPC1": gdp.to_numpy(), "GDPDEF": dfl.reindex(gdp.index).to_numpy()},
                     index=gdp.index.to_period("Q"))
    d["FEDFUNDS"] = ffq.reindex(d.index).to_numpy()
    d.insert(0, "q", [(p.year - 1960) * 4 + p.quarter - 1 for p in d.index])
    d.insert(0, "date", d.index.to_timestamp())
    return d.reset_index(drop=True)


def ff_monthly() -> pd.DataFrame:
    """Monthly FEDFUNDS from 1954m7; ``t`` is the Stata month (1960m1 = 0)."""
    ff = _fred_xlsx("FEDFUNDS", "Monthly")
    return pd.DataFrame({"t": [(d.year - 1960) * 12 + d.month - 1 for d in ff.index],
                         "fedfunds": ff.to_numpy()})


def rr() -> pd.DataFrame:
    d = pd.read_excel(fetch("RR_monetary_shock_quarterly.xlsx"))
    d["date"] = pd.to_datetime(d["date"])
    d.insert(1, "q", [(t.year - 1960) * 4 + (t.month - 1) // 3 for t in d["date"]])
    return d


def md() -> tuple[pd.DataFrame, pd.Series]:
    """FRED-MD 2025-12: data (``t`` = Stata month, 1960m1 = 0) and transformation codes."""
    raw = pd.read_csv(fetch("2025-12-MD.csv"))
    tcode = raw.iloc[0, 1:].astype(float)
    d = raw.iloc[1:].copy()
    d = d[d["sasdate"].notna()]
    dates = pd.to_datetime(d["sasdate"], format="%m/%d/%Y")
    d = d.drop(columns="sasdate").apply(pd.to_numeric, errors="coerce").astype("float64")
    d.insert(0, "t", [(t.year - 1960) * 12 + t.month - 1 for t in dates])
    d.insert(0, "date", dates.to_numpy())
    return d.reset_index(drop=True), tcode


def nfci() -> pd.DataFrame:
    d = pd.read_csv(fetch("NFCI.csv"))
    return d


def gvar() -> pd.DataFrame:
    return pd.read_csv(fetch("gvar_simulated_data.csv"))


def write_stata_copies() -> None:
    """The CSV files the do-files read."""
    for n in (1, 2, 3):
        ex(n).to_csv(CACHE / f"ex{n}.csv", index=False)
    qd().to_csv(CACHE / "qd.csv", index=False)
    fred3().drop(columns="date").to_csv(CACHE / "fred3.csv", index=False)
    ff_monthly().to_csv(CACHE / "ffm.csv", index=False)
    rr().drop(columns="date").to_csv(CACHE / "rr.csv", index=False)
    d, tc = md()
    d.drop(columns="date").to_csv(CACHE / "md.csv", index=False)
    tc.rename("tcode").to_csv(CACHE / "md_tcode.csv", index=False)  # one per column after t, in order
    gvar().to_csv(CACHE / "gvar.csv", index=False)


if __name__ == "__main__":
    for f in FILES:
        fetch(f)
    write_stata_copies()
    print(f"data in {CACHE}")
