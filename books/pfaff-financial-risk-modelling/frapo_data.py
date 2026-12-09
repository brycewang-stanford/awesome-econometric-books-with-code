"""Load the data of Pfaff, *Financial Risk Modelling and Portfolio Optimisation with R* (2e, 2016).

The book's R code (``inst/BookEx/C2R1.R`` ... ``C14R9.R``) ships in Pfaff's
CRAN package FRAPO, and so do most of its data sets. The rest come from
other CRAN packages and from base R. Everything is downloaded from the
GitHub mirror of CRAN (``github.com/cran/<package>``) at a fixed release tag:

- FRAPO 0.4-2: ESCBFX, EuroStoxx50, FTSE100, INDTRACK1-6, MIBTEL, MultiAsset,
  NASDAQ, SP500, StockIndex, StockIndexAdj, StockIndexAdjD
- QRM 0.4-35: DJ.df (Ch. 9)
- fBasics 4052.98: DowJones30, nyse (Ch. 6-7)
- fPortfolio 4023.84: SPISECTOR (Ch. 11)
- AER 1.2-17: NYSESW (Ch. 8)
- evir 1.7-4: bmw, siemens (Ch. 3, 7)
- R's datasets package (R source, a pinned commit of github.com/wch/r-source):
  EuStockMarkets (Ch. 3, 9, 13)

The files are downloaded once into ``~/.cache/frapo-data`` (override with
``FRAPO_CACHE``) and kept there as published.

``read("StockIndex")`` returns one data set as a pandas DataFrame. R data
files are read with ``rdata`` (no R needed). Dates are kept: time series
(``zoo``, ``xts``, ``timeSeries``, evir's dated vectors) and data frames whose
row names are dates get a ``DatetimeIndex`` named ``date``; EuStockMarkets, an
R ``ts``, gets its time in years (``1991.4962...``) as an index named
``time``. The INDTRACK matrices have no dates (291 weekly observations).

    python frapo_data.py        # download everything once and list the data sets
"""

from __future__ import annotations

import gzip
import io
import os
import re
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

CACHE = Path(os.environ.get("FRAPO_CACHE", Path.home() / ".cache" / "frapo-data"))

CRAN = "https://raw.githubusercontent.com/cran/{pkg}/{tag}/data/{file}"
RSRC = ("https://raw.githubusercontent.com/wch/r-source/68010eaf4fe1fb85e374f83de1b6c06e4d92f97d/"
        "src/library/datasets/data/{file}")
FRAPO = [
    "ESCBFX", "EuroStoxx50", "FTSE100", "INDTRACK1", "INDTRACK2", "INDTRACK3", "INDTRACK4",
    "INDTRACK5", "INDTRACK6", "MIBTEL", "MultiAsset", "NASDAQ", "SP500", "StockIndex",
    "StockIndexAdj", "StockIndexAdjD",
]
# name -> download URL
SOURCES: dict[str, str] = {
    **{n: CRAN.format(pkg="FRAPO", tag="0.4-2", file=f"{n}.rda") for n in FRAPO},
    "DJ.df": CRAN.format(pkg="QRM", tag="0.4-35", file="DJ.df.RData"),
    "DowJones30": CRAN.format(pkg="fBasics", tag="4052.98", file="DowJones30.csv.gz"),
    "nyse": CRAN.format(pkg="fBasics", tag="4052.98", file="nyse.csv.gz"),
    "SPISECTOR": CRAN.format(pkg="fPortfolio", tag="4023.84", file="SPISECTOR.rda"),
    "NYSESW": CRAN.format(pkg="AER", tag="1.2-17", file="NYSESW.rda"),
    "bmw": CRAN.format(pkg="evir", tag="1.7-4", file="bmw.rda"),
    "siemens": CRAN.format(pkg="evir", tag="1.7-4", file="siemens.rda"),
    "EuStockMarkets": RSRC.format(file="EuStockMarkets.R"),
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
    """The data sets, in the order above."""
    return list(SOURCES)


def path(name: str) -> Path:
    """The cached file of one data set, downloaded first if needed."""
    url = SOURCES[name]
    p = CACHE / url.rsplit("/", 1)[-1]
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        tmp = p.with_suffix(p.suffix + ".part")
        tmp.write_bytes(_download(url))
        tmp.replace(p)
    return p


def fetch_all() -> None:
    """Download every data set (once)."""
    for name in SOURCES:
        path(name)


def _rda_frame(file: Path) -> pd.DataFrame:
    """The one object saved in an R data file, as a DataFrame.

    ``rdata`` reads the file without R. Dates are kept: ``Date``/``POSIXct``
    become datetimes; ``zoo``/``xts`` and ``timeSeries`` objects get their
    time index, named ``date``; a matrix keeps its column names.
    """
    import warnings

    import numpy as np
    import rdata
    from rdata.conversion import DEFAULT_CLASS_MAP

    def dates(days, attrs):
        return pd.to_datetime(np.asarray(days, dtype="float64"), unit="D")

    def stamps(secs, attrs):
        return pd.to_datetime(np.asarray(secs, dtype="float64"), unit="s")

    def periods(per_year):
        def convert(t, attrs):  # zoo's yearmon / yearqtr: fractional years
            t = np.asarray(t, dtype="float64")
            year = np.floor(t + 1e-9)
            step = np.rint((t - year) * per_year).astype(int)
            return pd.to_datetime({"year": year.astype(int), "month": 1 + step * (12 // per_year),
                                   "day": 1})
        return convert

    def frame(values, names, index):
        values = np.asarray(values)
        if values.ndim == 1:
            values = values.reshape(-1, 1)
        return pd.DataFrame(values, columns=names, index=pd.Index(index, name="date"))

    def colnames(obj, attrs, n):
        dimnames = attrs.get("dimnames")
        if dimnames is not None and len(dimnames) > 1 and dimnames[1] is not None:
            return [str(c) for c in dimnames[1]]
        return [file.stem] if n == 1 else [f"V{j + 1}" for j in range(n)]

    def zoo(obj, attrs):
        values = np.asarray(obj)
        n = 1 if values.ndim == 1 else values.shape[1]
        index = attrs["index"]
        if isinstance(index, pd.Series):
            index = pd.DatetimeIndex(index)
        if not isinstance(index, pd.DatetimeIndex):
            # xts keeps seconds since 1970 whatever the time class
            index = pd.to_datetime(np.asarray(index, dtype="float64"), unit="s")
            tclass = attrs.get("tclass", attrs.get(".indexCLASS"))
            if tclass is not None and "Date" in list(tclass):
                index = index.normalize()
        return frame(values, colnames(obj, attrs, n), index)

    def time_series(obj, attrs):  # S4 class timeSeries (Rmetrics)
        values = np.asarray(obj)
        n = 1 if values.ndim == 1 else values.shape[1]
        names = [str(u) for u in attrs["units"]] if "units" in attrs else colnames(obj, attrs, n)
        return frame(values, names, pd.to_datetime(np.asarray(attrs["positions"], dtype="float64"), unit="s"))

    classes = dict(DEFAULT_CLASS_MAP, Date=dates, POSIXct=stamps, POSIXt=stamps, zoo=zoo,
                   xts=zoo, timeSeries=time_series, yearmon=periods(12), yearqtr=periods(4))
    parsed = rdata.parser.parse_file(file)
    with warnings.catch_warnings():  # files saved without an encoding mark are ASCII
        warnings.filterwarnings("ignore", "Unknown encoding", UserWarning)
        obj = next(iter(rdata.conversion.convert(parsed, classes).values()))
    if isinstance(obj, pd.DataFrame):
        obj.columns = [str(c) for c in obj.columns]
        rows = obj.index.astype(str)
        if rows.str.fullmatch(r"\d{4}-\d{2}-\d{2}").all():  # dates as row names
            obj.index = pd.DatetimeIndex(pd.to_datetime(rows), name="date")
        elif rows.str.fullmatch(r"\d+").all():                # R's default row names
            obj = obj.reset_index(drop=True)
        return obj
    if isinstance(obj, pd.Series):  # an R ts: the index is the time
        time = pd.Index(np.asarray(obj.index, dtype="float64"), name="time")
        return pd.DataFrame({file.stem: obj.to_numpy()}, index=time)
    # a matrix or a plain vector; a vector may carry its dates in "times" (evir)
    attrs = rdata.conversion.convert_attrs(parsed.object.value[0],
                                           rdata.conversion.SimpleConverter(classes)._convert_next)
    values = np.asarray(getattr(obj, "values", obj))
    n = 1 if values.ndim == 1 else values.shape[1]
    index = attrs.get("times")
    if index is None:
        return pd.DataFrame(values.reshape(len(values), n), columns=colnames(obj, attrs, n))
    if not isinstance(index, pd.DatetimeIndex):
        index = pd.to_datetime(np.asarray(index, dtype="float64"), unit="s")
    return frame(values, colnames(obj, attrs, n), index)


def _rmetrics_csv(file: Path) -> pd.DataFrame:
    """fBasics' ``data/*.csv.gz``: ';'-separated, dates in the first column."""
    with gzip.open(file, "rt") as f:
        d = pd.read_csv(f, sep=";")
    first = d.columns[0]
    d.index = pd.DatetimeIndex(pd.to_datetime(d.pop(first), format="%Y-%m-%d"), name="date")
    return d


def _r_ts_dump(file: Path) -> pd.DataFrame:
    """A ts written as R code in R's sources: ``ts(t(matrix(data = c(...), nrow = k)), start, frequency)``."""
    text = file.read_text()
    body = text[text.index("c(") + 2:text.index(")", text.index("c("))]
    values = np.array([float(v) for v in body.replace("\n", " ").split(",")])
    nrow = int(re.search(r"nrow\s*=\s*(\d+)", text).group(1))
    start = [int(v) for v in re.search(r"start\s*=\s*c\((\d+)\s*,\s*(\d+)\)", text).groups()]
    freq = int(re.search(r"frequency\s*=\s*(\d+)", text).group(1))
    cols = re.findall(r'"([^"]+)"', text[text.index("colnames"):])
    values = values.reshape(-1, nrow)           # R fills the k x n matrix by column
    t = start[0] + (start[1] - 1 + np.arange(len(values))) / freq
    return pd.DataFrame(values, columns=cols, index=pd.Index(t, name="time"))


def read(name: str) -> pd.DataFrame:
    """One data set as a pandas DataFrame (see the module docstring for the index)."""
    p = path(name)
    if p.name.endswith(".csv.gz"):
        return _rmetrics_csv(p)
    if p.suffix == ".R":
        return _r_ts_dump(p)
    return _rda_frame(p)


# data sets (and columns) the Stata reference runs read, written by write_csv()
STATA_CSV = {
    "siemens": None, "EuStockMarkets": None, "DowJones30": ["HWP", "BA"], "SP500": ["QCOM"],
    "NYSESW": None, "DJ.df": ["GM", "UTX"], "StockIndex": None, "SPISECTOR": None,
    "INDTRACK6": None, "StockIndexAdjD": None, "ESCBFX": None,
}


def write_csv() -> Path:
    """CSV copies (``%.17g``) of the data sets in ``STATA_CSV`` for the Stata
    reference runs, in ``<cache>/csv``. Dates become a ``date`` column
    (YYYY-MM-DD); ``EuStockMarkets`` keeps its time in years as ``time`` and
    gets a row number ``obs``; the INDTRACK matrices get ``obs``."""
    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    for name, cols in STATA_CSV.items():
        d = read(name)
        if name == "DJ.df":
            d = d.set_index(d["DATE"].dt.round("D").rename("date"))[cols]
        elif cols is not None:
            d = d[cols]
        d = d.copy()
        if isinstance(d.index, pd.DatetimeIndex):
            d.index = d.index.strftime("%Y-%m-%d")
            d = d.reset_index()
        elif d.index.name == "time":
            d = d.reset_index()
            d.insert(0, "obs", np.arange(1, len(d) + 1))
        else:
            d.insert(0, "obs", np.arange(1, len(d) + 1))
        d.to_csv(out / f"{name.replace('.', '_')}.csv", index=False, float_format="%.17g")
    return out


if __name__ == "__main__":
    fetch_all()
    print("CSV copies for Stata in", write_csv())
    for n in names():
        d = read(n)
        print(f"{n:16s} {d.shape[0]:6d} x {d.shape[1]:<5d}")
    print(f"{len(names())} data sets in {CACHE}")
