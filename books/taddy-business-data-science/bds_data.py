"""Load the data of Matt Taddy, *Business Data Science* (McGraw-Hill, 2019).

The book's R scripts read their data from the ``examples/`` folder of the
author's repository TaddyLab/BDS. ``read(name)`` fetches the same files from
a fixed commit and keeps a copy under ``~/.cache/bds-data`` (override with
``BDS_CACHE``). A few examples load data sets that ship with R packages
(``data(fgl)``, ``data(basque)``, ``data(congress109)``, ...); these come
from the CRAN mirrors on GitHub at fixed commits, ``airquality`` from the
Rdatasets archive, and the GWAS p-values of ``lipids.R`` from the Global
Lipids Genetics Consortium's download page (the repository does not hold
them).

* ``names()`` lists the data sets, ``path(name)`` downloads one file and
  returns its local path, ``read(name)`` returns it as a DataFrame as the
  book's R code reads it (``read_sparse`` for the sparse count matrices of
  textir), ``fetch_all()`` downloads everything.
* ``save(df, name)`` writes a derived table (a design matrix, fold labels,
  random draws) as ``<cache>/csv/<name>.csv`` with ``%.17g``, for the
  do-files; the chapter scripts call it, so run a chapter script before its
  do-file. ``python bds_data.py`` downloads everything and writes the CSV
  copies of the raw data the do-files read.
"""

from __future__ import annotations

import gzip
import os
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

CACHE = Path(os.environ.get("BDS_CACHE") or Path.home() / ".cache" / "bds-data")
CSV = CACHE / "csv"

BDS = ("https://raw.githubusercontent.com/TaddyLab/BDS/"
       "1191b354a7b6e5dafd16de863eeb84267d693b9e/examples/")
OHIE = "OHIE_Public_Use_Files/OHIE_Data/"
CRAN = "https://raw.githubusercontent.com/cran/"
RDATASETS = ("https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/"
             "1dcc2bf5f955cc1224a3e1307256e1fe86b68dae/csv/")

# name -> URL. The names are the file names of TaddyLab/BDS/examples.
FILES = {f: BDS + f for f in [
    "web-browsers.csv", "browser-domains.csv", "browser-sites.txt", "browser-totalspend.csv",
    "oj.csv", "spam.csv", "airline.csv", "dja.csv", "pickup.csv", "stocks.csv", "tbills.csv",
    "bigstocks.csv", "semiconductor.csv", "credit.csv", "RD.csv", "paidsearch.csv",
    "abortion.dat", "us_cellphone.csv", "dominicks-beer.rda", "protein.csv",
    "rollcall-votes.csv", "rollcall-members.csv", "nbc_showdetails.csv", "nbc_pilotsurvey.csv",
    "nbc_demographics.csv", "gasoline.csv", "wine.csv", "CAhousing.csv", "prostate.csv",
]}
FILES.update({f: BDS + OHIE + f for f in [
    "oregonhie_descriptive_vars.dta", "oregonhie_stateprograms_vars.dta",
    "oregonhie_survey12m_vars.dta",
]})
FILES.update({
    # R package data: data(fgl), data(mcycle) (MASS 7.3-66), data(basque) (Synth 1.1-10),
    # data(congress109), data(we8there) (textir 2.0-5), data(airquality) (R datasets)
    "fgl.rda": CRAN + "MASS/09cbdbe741b14d88191a14972e7044ed31285746/data/fgl.rda",
    "mcycle.rda": CRAN + "MASS/09cbdbe741b14d88191a14972e7044ed31285746/data/mcycle.rda",
    "basque.rda": CRAN + "Synth/ff03e7fdac238e1d3303d48c1a077cc7f8766a99/data/basque.rda",
    "congress109.rda": CRAN + "textir/c501b53a3d7a15ebc33d4ee7fa562ebb5c6d3946/data/congress109.rda",
    "we8there.rda": CRAN + "textir/c501b53a3d7a15ebc33d4ee7fa562ebb5c6d3946/data/we8there.rda",
    "airquality.csv": RDATASETS + "datasets/airquality.csv",
    # lipids.R: Willer et al. (2013), joint GWAS meta-analysis of LDL cholesterol
    "jointGwasMc_LDL.txt.gz": "https://csg.sph.umich.edu/willer/public/lipids2013/jointGwasMc_LDL.txt.gz",
})


def names() -> list[str]:
    """The files this module can download."""
    return list(FILES)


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


def path(name: str) -> Path:
    """Local path of a file (downloaded on first use)."""
    p = CACHE / name
    if not p.exists():
        p.parent.mkdir(parents=True, exist_ok=True)
        tmp = p.with_suffix(p.suffix + ".part")
        tmp.write_bytes(_download(FILES[name]))
        tmp.rename(p)
    return p


def _rda(name: str) -> dict:
    import rdata

    constructors = {**rdata.conversion.DEFAULT_CLASS_MAP, "dgCMatrix": lambda obj, attrs: obj}
    parsed = rdata.parser.parse_file(path(name))
    return rdata.conversion.convert(parsed, constructors)


def _sparse(obj):
    """A dgCMatrix (as rdata returns it) as a scipy CSC matrix with its row and column names."""
    from scipy import sparse

    a = obj.attributes if hasattr(obj, "attributes") else obj
    get = (lambda k: a[k]) if isinstance(a, dict) else (lambda k: getattr(a, k))
    nrow, ncol = (int(v) for v in get("Dim"))
    m = sparse.csc_matrix((np.asarray(get("x"), float), np.asarray(get("i")), np.asarray(get("p"))),
                          shape=(nrow, ncol))
    dimnames = get("Dimnames")
    if isinstance(dimnames, dict):  # named dimnames (Docs, Terms)
        dimnames = list(dimnames.values())
    rows, cols = ([str(v) for v in d] if d is not None else None for d in dimnames)
    return m, rows, cols


def read_sparse(name: str):
    """A sparse count matrix of textir: ``congress109Counts`` or ``we8thereCounts``.

    Returns ``(matrix, row names, column names)``; the matrix is ``scipy.sparse.csc_matrix``.
    """
    rda = {"congress109Counts": "congress109.rda", "we8thereCounts": "we8there.rda"}[name]
    return _sparse(_rda(rda)[name])


def read(name: str) -> pd.DataFrame:
    """A data set as the book's R code reads it.

    ``name`` is a file name of the repository (``"oj.csv"``), a Stata file of
    the Oregon experiment (``"oregonhie_survey12m_vars.dta"``, value labels as
    categories, as ``foreign::read.dta``), an R data set (``"fgl"``,
    ``"mcycle"``, ``"basque"``, ``"airquality"``, ``"congress109Ideology"``,
    ``"we8thereRatings"``), an object of ``dominicks-beer.rda`` (``"wber"``,
    ``"upc"``), or ``"lipids"`` (the GWAS p-values).
    """
    if name in ("fgl", "mcycle", "basque"):
        df = _rda(name + ".rda")[name]
        return df.reset_index(drop=True) if name != "fgl" else df
    if name == "congress109Ideology":
        return _rda("congress109.rda")[name]
    if name == "we8thereRatings":
        return _rda("we8there.rda")[name]
    if name in ("wber", "upc"):
        # converting the .rda takes minutes: keep the result next to it
        pkl = CACHE / f"dominicks-beer-{name}.pkl"
        if not pkl.exists():
            beer = _rda("dominicks-beer.rda")
            for k in ("wber", "upc"):
                beer[k].to_pickle(CACHE / f"dominicks-beer-{k}.pkl")
        return pd.read_pickle(pkl)
    if name == "airquality":
        return pd.read_csv(path("airquality.csv")).drop(columns="rownames")
    if name == "lipids":
        with gzip.open(path("jointGwasMc_LDL.txt.gz"), "rt") as fh:
            return pd.read_csv(fh, sep="\t", usecols=["rsid", "P-value"])
    if name.endswith(".dta"):
        return pd.read_stata(path(name), convert_categoricals=True)
    if name == "abortion.dat":
        # read.table("abortion.dat", skip=1, sep="\t"): the header line is skipped
        return pd.read_csv(path(name), sep="\t", skiprows=1, header=None)
    if name == "browser-sites.txt":
        return pd.DataFrame({"site": path(name).read_text().split()})
    if name == "protein.csv":
        return pd.read_csv(path(name), index_col=0, skipinitialspace=True)
    if name in ("browser-totalspend.csv", "nbc_showdetails.csv", "nbc_demographics.csv"):
        return pd.read_csv(path(name), index_col=0)
    if name == "bigstocks.csv":
        return pd.read_csv(path(name), header=None, names=["ticker", "cap"])
    return pd.read_csv(path(name))


def ohie():
    """The Oregon Health Insurance Experiment as ``ORhealth.R`` prepares it.

    Rows: the 12-month mail survey responders with all six responses.
    Returns ``(P, Y, X)``: ``P`` the design (``person_id``, ``household_id``,
    ``numhh`` coded 1, 2, 3 for 1, 2, 3+, ``medicaid``, ``selected``,
    ``doc_any_12m``, ``weight``); ``Y`` the six responses (0/1 for the
    "any" ones); ``X`` the 12-month survey's columns 121 to 146 (household
    size capped at 10) and the month the survey came back.
    """
    descr = read("oregonhie_descriptive_vars.dta")
    prgm = read("oregonhie_stateprograms_vars.dta")
    s12 = read("oregonhie_survey12m_vars.dta")
    P = descr[["person_id", "household_id"]].copy()
    P["numhh"] = descr["numhh_list"].cat.codes + 1
    P["medicaid"] = (prgm["ohp_all_ever_firstn_30sep2009"] == "Enrolled").astype(float)
    P["selected"] = (descr["treatment"] == "Selected").astype(float)
    ycols = ["doc_any_12m", "doc_num_mod_12m", "er_any_12m", "er_num_mod_12m",
             "hosp_any_12m", "hosp_num_mod_12m"]
    Y = s12[["weight_12m"] + ycols].copy()
    for v in ["doc_any_12m", "er_any_12m", "hosp_any_12m"]:
        Y[v] = (Y[v] == "Yes").astype(float).where(Y[v].notna())
    X = s12.iloc[:, 120:147].copy()
    X["dt_returned"] = s12["dt_returned_12m"].dt.strftime("%Y-%m").astype("category")
    keep = (s12["sample_12m_resp"] == "12m mail survey responder") & Y.notna().all(axis=1)
    P, Y, X = (d[keep].reset_index(drop=True) for d in (P, Y, X))
    X["hhsize_12m"] = X["hhsize_12m"].where(~(X["hhsize_12m"] > 10), 10)
    X = X.drop(columns="num19_12m")
    P["doc_any_12m"] = Y["doc_any_12m"]
    P["weight"] = Y.pop("weight_12m")
    return P, Y, X


def fetch_all() -> None:
    """Download every file."""
    for name in FILES:
        path(name)


def save(df: pd.DataFrame, name: str) -> Path:
    """Write a table for the do-files as ``<cache>/csv/<name>.csv``."""
    CSV.mkdir(parents=True, exist_ok=True)
    out = CSV / f"{name}.csv"
    df.to_csv(out, index=False, float_format="%.17g")
    return out


def write_csv() -> None:
    """CSV copies of the R data sets and text files the do-files read."""
    save(read("fgl").reset_index(drop=True), "fgl")
    save(read("airquality"), "airquality")
    save(read("basque"), "basque")
    ab = read("abortion.dat")
    ab.columns = ["state", "year", "pop", "y_viol", "y_prop", "y_murd", "a_murd", "a_viol",
                  "a_prop", "prison", "police", "ur", "inc", "pov", "afdc", "gun", "beer"]
    save(ab, "abortion")
    save(read("protein.csv").reset_index(names="country"), "protein")
    save(read("lipids")[["P-value"]].rename(columns={"P-value": "p"}), "lipids_p")


if __name__ == "__main__":
    fetch_all()
    write_csv()
    print(f"data in {CACHE}")
