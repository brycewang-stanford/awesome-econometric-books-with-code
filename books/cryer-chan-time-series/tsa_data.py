"""Load the data of Cryer and Chan, *Time Series Analysis with Applications in
R* (2nd ed., Springer, 2008).

The book's data sets are those of the authors' R package TSA. This module
downloads its ``.rda`` files from the GitHub mirror of CRAN
(https://github.com/cran/TSA, release 1.3.1) once into ``~/.cache/tsa-data``
(override with ``TSA_CACHE``) and reads them with ``rdata``, so neither R nor
Stata is needed. ``hkrate`` (Chapter 12) is not in the package: it comes
from Chan's page for the book (https://homepage.stat.uiowa.edu/~kchan/TSA.htm).

``read(name)`` returns one data set as a pandas DataFrame. Time series are
indexed by R's ``time(x)`` (a float, 1960.25 for 1960 Q2; index name
``time``) with the frequency in ``df.attrs["frequency"]``; a univariate series
has one column named after the data set. ``python tsa_data.py`` downloads
everything, lists the data sets and writes the CSV copies that the Stata
reference runs read (``write_csv``).
"""

from __future__ import annotations

import os
import time
import urllib.request
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

MIRROR = "https://raw.githubusercontent.com/cran/TSA/1.3.1/data/"
HKRATE = "https://homepage.stat.uiowa.edu/~kchan/TSA/hkrate.dat"
PACKAGE = ["CREF", "JJ", "SP", "airmiles", "airpass", "ar1.2.s", "ar1.s", "ar2.s", "arma11.s", "beersales", "bluebird", "bluebirdlite", "boardings", "co2", "color", "cref.bond", "days", "deere1", "deere2", "deere3", "eeg", "electricity", "euph", "explode.s", "flow", "gold", "google", "hare", "hours", "ima22.s", "larain", "ma1.1.s", "ma1.2.s", "ma2.s", "milk", "oil.price", "oilfilters", "prescrip", "prey.eq", "retail", "robot", "rwalk", "spots", "spots1", "star", "tbone", "tempdub", "tuba", "units", "usd.hkd", "veilleux", "wages", "winnebago"]
CACHE = Path(os.environ.get("TSA_CACHE") or Path.home() / ".cache" / "tsa-data")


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
    return sorted(PACKAGE + ["hkrate"], key=str.lower)


def path(name: str) -> Path:
    """The cached raw file of a data set (downloaded once)."""
    if name == "hkrate":
        p, url = CACHE / "hkrate.dat", HKRATE
    elif name in PACKAGE:
        p, url = CACHE / f"{name}.rda", f"{MIRROR}{name}.rda"
    else:
        raise KeyError(f"{name}: not a data set of the book")
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(url))
    return p


def fetch_all() -> Path:
    for name in names():
        path(name)
    return CACHE


def read(name: str) -> pd.DataFrame:
    """One data set (see the module's docstring)."""
    if name == "hkrate":   # one number a line; the script reads it with scan()
        return pd.DataFrame({"hkrate": np.loadtxt(path(name))})
    objs = read_rda(path(name))
    return objs[name] if name in objs else next(iter(objs.values()))


# ---- reading R's .rda files without R (rdata), keeping time indexes ---------

def _names(attrs, key="names"):
    v = attrs.get(key)
    return None if v is None else [str(x) for x in np.asarray(v).ravel()]


def _matrix(obj, attrs) -> pd.DataFrame:
    """A vector or matrix (ndarray or xarray) as a DataFrame with R's column names."""
    arr = np.asarray(obj.values if hasattr(obj, "values") and not isinstance(obj, np.ndarray) else obj)
    if arr.ndim == 1:
        return pd.DataFrame({"value": arr})
    arr = arr.reshape(arr.shape[0], -1)
    cols = None
    dimnames = attrs.get("dimnames")
    if dimnames is not None and len(dimnames) > 1 and dimnames[1] is not None:
        cols = [str(c) for c in np.asarray(dimnames[1]).ravel()]
    if cols is None or len(cols) != arr.shape[1]:
        cols = [f"V{j + 1}" for j in range(arr.shape[1])]
    out = pd.DataFrame(arr, columns=cols)
    if dimnames is not None and len(dimnames) > 0 and dimnames[0] is not None:
        rows = [str(r) for r in np.asarray(dimnames[0]).ravel()]
        if len(rows) == len(out):
            out.index = rows
    return out


def _ts(obj, attrs) -> pd.DataFrame:
    """R ``ts``/``mts``: a DataFrame indexed by R's ``time(x)`` (float), plus ``frequency``."""
    start, _end, freq = (float(v) for v in np.asarray(attrs["tsp"]).ravel())
    out = _matrix(obj, attrs)
    out.index = pd.Index(start + np.arange(len(out)) / freq, name="time")
    out.attrs["frequency"] = freq
    return out


def _zoo(obj, attrs) -> pd.DataFrame:
    """xts/zoo: a DataFrame indexed by the dates (``date``) or by R's numeric time (``time``)."""
    out = _matrix(obj, attrs)
    idx = np.asarray(attrs["index"]).ravel()
    cls = " ".join(str(c) for c in np.asarray(attrs.get("class", [])).ravel())
    tcls = " ".join(str(c) for c in np.asarray(attrs.get("tclass", attrs.get(".indexCLASS", [""]))).ravel())
    if "xts" in cls:          # xts keeps its index in seconds, whatever the time class
        out.index = pd.to_datetime(idx, unit="s")
        if "Date" in tcls:
            out.index = out.index.normalize()
        out.index.name = "date"
    elif "Date" in tcls:
        out.index = pd.to_datetime(idx, unit="D")
        out.index.name = "date"
    else:                     # a numeric index (zooreg, yearmon, yearqtr): R's time, as for ts
        out.index = pd.Index(idx.astype(float), name="time")
        if "frequency" in attrs:
            out.attrs["frequency"] = float(np.asarray(attrs["frequency"]).ravel()[0])
    return out


def _data_frame(obj, attrs) -> pd.DataFrame:
    items = obj.items() if isinstance(obj, dict) else zip(_names(attrs) or [], obj)
    cols = {}
    for name, col in items:
        if isinstance(col, pd.DataFrame):
            for c in col.columns:
                cols[f"{name}.{c}"] = col[c].to_numpy()
        elif isinstance(col, (pd.Series, pd.Categorical)):
            cols[str(name)] = col
        else:
            arr = np.asarray(getattr(col, "values", col))
            if arr.ndim == 2:
                for j in range(arr.shape[1]):
                    cols[f"{name}.{j + 1}"] = arr[:, j]
            else:
                cols[str(name)] = arr
    out = pd.DataFrame({k: (v.to_numpy() if isinstance(v, pd.Series) else v) for k, v in cols.items()})
    rows = attrs.get("row.names")
    if rows is not None and not isinstance(rows, np.ma.MaskedArray):
        rows = np.asarray(rows).ravel()
        labels = [str(r) for r in rows]
        if rows.dtype.kind in "UO" and len(labels) == len(out) \
                and labels != [str(i) for i in range(1, len(out) + 1)]:
            out.index = labels
    return out


def _convert(obj):
    """What ``read`` returns for one R object."""
    if isinstance(obj, pd.DataFrame):
        return obj
    if isinstance(obj, pd.Series):
        return obj.to_frame("value")
    if isinstance(obj, dict):
        return {k: _convert(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_convert(v) for v in obj]
    if isinstance(obj, (np.ndarray,)) or hasattr(obj, "dims"):
        return _matrix(obj, {"dimnames": [None, list(obj.coords[obj.dims[1]].values)]}
                       if hasattr(obj, "dims") and len(obj.dims) == 2 and obj.dims[1] in obj.coords else {})
    return obj


def read_rda(file: Path) -> dict:
    """Every object of an ``.rda`` file, converted: data frames, time series and
    matrices become DataFrames (ts and zooreg indexed by ``time``, xts by ``date``);
    R lists become dicts or lists of them."""
    import rdata
    from rdata.conversion import DEFAULT_CLASS_MAP

    cmap = dict(DEFAULT_CLASS_MAP, ts=_ts, mts=_ts, xts=_zoo, zoo=_zoo, zooreg=_zoo)
    cmap["data.frame"] = _data_frame
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        objs = rdata.read_rda(str(file), constructor_dict=cmap)
    out = {}
    for name, obj in objs.items():
        value = _convert(obj)
        if isinstance(value, pd.DataFrame) and list(value.columns) == ["value"]:
            value = value.rename(columns={"value": name})
        out[name] = value
    return out


# ---- CSV copies for the Stata reference runs ---------------------------------

# the data sets the chapter scripts use; their CSV copies are what Stata reads
CSV_SETS = ["rwalk", "tempdub", "ma1.1.s", "ma1.2.s", "ma2.s", "ar1.s", "ar1.2.s", "ar2.s",
            "arma11.s", "oil.price", "larain", "color", "hare", "co2", "milk", "electricity",
            "bluebird", "boardings", "CREF", "usd.hkd", "star", "robot", "flow", "euph",
            "tbone", "veilleux", "spots"]


def stata_name(name: str) -> str:
    """A data set's or column's name as Stata reads it from the CSV file."""
    return name.replace(".", "_").lower()


def series(name: str) -> np.ndarray:
    """A univariate data set as a float array, in time order."""
    d = read(name)
    if d.shape[1] != 1:
        raise ValueError(f"{name} has {d.shape[1]} columns")
    return d.iloc[:, 0].to_numpy(float)


def sim_path(name: str) -> Path:
    """Where a chapter script writes simulated draws for the Stata run."""
    p = CACHE / "sim"
    p.mkdir(parents=True, exist_ok=True)
    return p / f"{name}.csv"


def write_csv() -> Path:
    """CSV copies of ``CSV_SETS`` in ``<cache>/csv``: ``t`` = 1..n, R's
    ``time`` when the data set is a time series, and the columns (a
    univariate series is named after its data set; dots become
    underscores)."""
    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    for name in CSV_SETS:
        d = read(name)
        if d.shape[1] == 1:
            d = d.set_axis([name], axis=1)
        f = pd.DataFrame({"t": np.arange(1, len(d) + 1)})
        if d.index.name == "time":
            f["time"] = d.index.to_numpy(float)
        for c in d.columns:
            f[stata_name(c)] = d[c].to_numpy(float)
        f.to_csv(out / f"{stata_name(name)}.csv", index=False, float_format="%.17g")
    return out


def _shape(x) -> str:
    if isinstance(x, pd.DataFrame):
        return f"{x.shape[0]} x {x.shape[1]}"
    return f"{type(x).__name__} of {len(x)}"


if __name__ == "__main__":
    fetch_all()
    failed = []
    for n in names():
        try:
            print(f"{n:28s} {_shape(read(n))}")
        except Exception as exc:  # report and go on
            failed.append(n)
            print(f"{n:28s} cannot be read ({type(exc).__name__}: {exc})")
    print(f"{len(names())} data sets in {CACHE}" + (f"; unreadable: {', '.join(failed)}" if failed else ""))
    print(f"CSV copies for Stata in {write_csv()}")
