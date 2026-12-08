"""Load the data of Hamilton, *Time Series Analysis* (Princeton University
Press, 1994).

Hamilton publishes no data files for the book's examples himself. His page
(https://econweb.ucsd.edu/~jhamilto/software.htm#book) links RcompHam94, an R
companion by Robert Bell and Matthieu Stigler that reproduces part of the
book (Chapters 1-4, 6, 8, 15-22) and ships its data: U.S. consumption and
income, GNP, the Treasury bill rate, the federal funds rate, industrial
production and the Italy-U.S. purchasing-power-parity data. This module
downloads that zip file (from the Wayback Machine's copy, see ``URL``) once into ``~/.cache/ham-data`` (override with
``HAM_CACHE``), unpacks ``RcompHam94/data/*.rda`` and reads them with
``rdata``, so neither R nor Stata is needed.

``read(name)`` returns one data set as a pandas DataFrame. The ``zooreg``
series are indexed by R's time (a float, 1947.25 for 1947 Q2; index name
``time``) with the frequency in ``df.attrs["frequency"]``; ``gnp1996`` and
``indprod`` are plain data frames with a date column. ``python ham_data.py``
downloads everything, lists the data sets and writes CSV copies for the
Stata reference runs (``write_csv``).
"""

from __future__ import annotations

import io
import os
import time
import urllib.request
import warnings
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

# Hamilton's server sends an incomplete certificate chain, which Python cannot
# verify; the Wayback Machine's copy is byte-identical (same MD5, checked 2026-12-07).
SOURCE = "https://econweb.ucsd.edu/~jhamilto/RcompHam94_0.1.zip"
URL = "https://web.archive.org/web/20200812184445id_/" + SOURCE
CACHE = Path(os.environ.get("HAM_CACHE", Path.home() / ".cache" / "ham-data"))
DATA = CACHE / "data"
NAMES = ["coninc", "fedfunds", "gnp1996", "gnpdata", "gnptbill", "indprod", "ppp"]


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
    """Download RcompHam94 once and unpack its ``data/*.rda``."""
    if not all((DATA / f"{n}.rda").exists() for n in NAMES):
        DATA.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(io.BytesIO(_download(URL))) as zf:
            for member in zf.namelist():
                if member.startswith("RcompHam94/data/") and member.endswith(".rda"):
                    (DATA / Path(member).name).write_bytes(zf.read(member))
    return DATA


def names() -> list[str]:
    return list(NAMES)


def path(name: str) -> Path:
    if name not in NAMES:
        raise KeyError(f"{name}: not one of {NAMES}")
    return fetch_all() / f"{name}.rda"


def read(name: str) -> pd.DataFrame:
    """One data set (see the module's docstring). ``gnptbill.rda`` also holds
    a copy of ``gnpdata``; ``read("gnptbill")`` returns the T-bill/GNP series."""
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


def write_csv() -> Path:
    """CSV copies of every data set in ``<cache>/csv`` for the Stata reference
    runs (``%.17g``, so Stata reads exactly the numbers Python reads). Time
    series get a column ``t`` with R's time and the columns ``year`` and
    ``period`` (quarter or month); ``gnp1996`` and ``indprod`` get ``year``,
    ``month`` and ``day`` of their date."""
    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    for n in NAMES:
        df = read(n)
        if "frequency" in df.attrs:
            f = df.attrs["frequency"]
            t = df.index.to_numpy(float)
            year = np.floor(t + 1e-9)
            df = df.reset_index(drop=True)
            df.insert(0, "period", np.round((t - year) * f).astype(int) + 1)
            df.insert(0, "year", year.astype(int))
            df.insert(0, "t", t)
        else:
            col = df.columns[0]
            d = pd.to_datetime(df[col].to_numpy(), unit="D")
            df = df.drop(columns=col)
            df.insert(0, "day", d.day)
            df.insert(0, "month", d.month)
            df.insert(0, "year", d.year)
        df.to_csv(out / f"{n}.csv", index=False, float_format="%.17g")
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
