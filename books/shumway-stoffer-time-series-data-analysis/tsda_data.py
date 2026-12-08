"""Load the data of Shumway and Stoffer, *Time Series: A Data Analysis Approach
Using R* (2nd ed., Chapman & Hall/CRC, 2026).

The book's data are those of the authors' R package astsa. Its source tarball
(``astsa_2.5.11.tar.gz``) is committed in the authors' repository
https://github.com/nickpoison/astsa; this module downloads it from a fixed
commit once into ``~/.cache/tsda-data`` (override with ``TSDA_CACHE``) and
unpacks ``data/*.rda``. The files are read with ``rdata``, so neither R nor
Stata is needed. (The other Shumway-Stoffer book in this repository,
``books/shumway-stoffer-time-series``, reads the same package with its own
module.)

``read(name)`` returns one data set as a pandas DataFrame:

- a time series (R ``ts``/``mts``) is indexed by R's ``time(x)`` (a float,
  e.g. 1960.25 for 1960 Q2; index name ``time``) and keeps its frequency in
  ``df.attrs["frequency"]``; a univariate series has one column named after
  the data set;
- an ``xts`` series (``djia``, ``sp500w``, ``lap.xts``) is indexed by date;
- a data frame or matrix keeps R's column names.

R lists (``fmri``, ``sleep1``, ``sleep2``) come back as dicts or lists of
DataFrames. ``series(name)`` gives one column as a Series. ``python tsda_data.py``
downloads everything, writes CSV copies of the series the Stata reference
runs read to ``<cache>/csv`` (``write_csv``) and lists the data sets.
"""

from __future__ import annotations

import os
import tarfile
import time
import urllib.request
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

COMMIT = "8be6b78b2532ee98fe994cf583650c4ea010f630"
TARBALL = "astsa_2.5.11.tar.gz"
URL = f"https://raw.githubusercontent.com/nickpoison/astsa/{COMMIT}/{TARBALL}"
CACHE = Path(os.environ.get("TSDA_CACHE", Path.home() / ".cache" / "tsda-data"))
DATA = CACHE / "data"
CSV = CACHE / "csv"    # copies of the series for the Stata reference runs
SIM = CACHE / "sim"    # simulated draws, written by the chapter scripts

# Data sets stored in a file of another name.
FILE = {"GNP": "GNP23", "GDP": "GDP23"}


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


def fetch_all() -> Path:
    """Download astsa's source once and unpack its ``data/*.rda``."""
    if not (DATA / "soi.rda").exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        tgz = CACHE / TARBALL
        if not tgz.exists():
            tgz.write_bytes(_download(URL))
        DATA.mkdir(exist_ok=True)
        with tarfile.open(tgz) as tar:
            for m in tar.getmembers():
                if m.name.startswith("astsa/data/") and m.name.endswith(".rda"):
                    (DATA / Path(m.name).name).write_bytes(tar.extractfile(m).read())
    return DATA


def names() -> list[str]:
    """Every data set of astsa."""
    stems = sorted(p.stem for p in fetch_all().glob("*.rda"))
    back = {v: k for k, v in FILE.items()}
    return sorted((back.get(s, s) for s in stems), key=str.lower)


def path(name: str) -> Path:
    p = fetch_all() / f"{FILE.get(name, name)}.rda"
    if not p.exists():
        raise KeyError(f"{name}: not an astsa data set")
    return p


def read(name: str):
    """One astsa data set (see the module's docstring for what comes back)."""
    objs = read_rda(path(name))
    return objs[name] if name in objs else next(iter(objs.values()))


def series(name: str, column: str | None = None) -> pd.Series:
    """One column of an astsa data set as a float Series indexed by R's time."""
    d = read(name)
    col = column if column is not None else d.columns[0]
    return pd.Series(d[col].to_numpy(float), index=d.index, name=column or name)


def sim_path(name: str) -> Path:
    """Where a chapter script writes a simulated draw for Stata to read."""
    SIM.mkdir(parents=True, exist_ok=True)
    return SIM / f"{name}.csv"


def to_csv(name: str, data) -> Path:
    """Write ``data`` (index = R time) to ``<cache>/csv/<name>.csv``: columns t, time, values."""
    CSV.mkdir(parents=True, exist_ok=True)
    d = data.to_frame() if isinstance(data, pd.Series) else data.copy()
    idx = d.index
    time_ = np.asarray(idx, float) if not isinstance(idx, pd.DatetimeIndex) else np.arange(1, len(d) + 1.0)
    out = pd.DataFrame({"t": np.arange(1, len(d) + 1), "time": time_})
    for c in d.columns:
        out[str(c)] = d[c].to_numpy(float)
    path = CSV / f"{name}.csv"
    out.to_csv(path, index=False, float_format="%.17g")
    return path


def write_csv() -> None:
    """Write every series the do-files read to ``<cache>/csv/`` (run once before Stata)."""
    to_csv("soirec", pd.DataFrame({"soi": series("soi"), "rec": series("rec")}))
    for name in ("salmon", "gtemp_land", "varve", "gnp", "USpop20", "birth", "cardox", "flu"):
        to_csv(name, series(name))
    to_csv("econ5", read("econ5"))
    lap = read("lap")
    to_csv("mort", pd.DataFrame({"cmort": series("cmort"), "tempr": series("tempr"),
                                 "part": series("part"), "co": lap["co"].to_numpy(float)}, index=lap.index))
    to_csv("lynx", pd.DataFrame({"Lynx": series("Lynx"), "Hare": series("Hare")}))
    to_csv("fmri1", read("fmri1").drop(columns="time"))
    to_csv("djia", read("djia")[["Close"]].rename(columns={"Close": "close"}))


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


def _shape(x) -> str:
    if isinstance(x, pd.DataFrame):
        return f"{x.shape[0]} x {x.shape[1]}"
    return f"{type(x).__name__} of {len(x)}"


if __name__ == "__main__":
    fetch_all()
    write_csv()
    failed = []
    for n in names():
        try:
            print(f"{n:28s} {_shape(read(n))}")
        except Exception as exc:  # report and go on
            failed.append(n)
            print(f"{n:28s} cannot be read ({type(exc).__name__}: {exc})")
    print(f"{len(names())} data sets in {CACHE}" + (f"; unreadable: {', '.join(failed)}" if failed else ""))
