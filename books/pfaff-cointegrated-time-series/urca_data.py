"""Load the data of Pfaff, *Analysis of Integrated and Cointegrated Time
Series with R* (2nd ed., Springer, 2008).

The book's data sets are those of the author's R packages urca and vars
(``Canada``). This module downloads their ``.rda`` files from the GitHub
mirror of CRAN (https://github.com/cran/urca, release 1.3-4;
https://github.com/cran/vars, release 1.6-1) once into ``~/.cache/urca-data``
(override with ``URCA_CACHE``) and reads them with ``rdata``, so neither R
nor Stata is needed.

``read(name)`` returns one data set as a pandas DataFrame. Time series
(``UKconsumption``, ``Canada``) are indexed by R's ``time(x)`` (a float,
1980.25 for 1980 Q2; index name ``time``) with the frequency in
``df.attrs["frequency"]``; the ``Raotbl*`` data frames keep R's row names
(``"1953.1"`` = 1953 Q1). ``python urca_data.py`` downloads everything, lists the data sets and
writes CSV copies for the Stata reference runs (``write_csv``).
"""

from __future__ import annotations

import os
import time
import urllib.request
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

MIRROR = "https://raw.githubusercontent.com/cran/"
# data set -> (package, release, file)
FILES = {
    name: ("urca", "1.3-4", f"{name}.rda")
    for name in ["Raotbl1", "Raotbl2", "Raotbl3", "Raotbl4", "Raotbl5", "Raotbl6", "Raotbl7",
                 "UKconinc", "UKconsumption", "UKpppuip", "denmark", "ecb", "finland",
                 "npext", "nporg"]
}
FILES["Canada"] = ("vars", "1.6-1", "Canada.RData")
CACHE = Path(os.environ.get("URCA_CACHE", Path.home() / ".cache" / "urca-data"))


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


def path(name: str) -> Path:
    """The cached ``.rda`` file of a data set (downloaded once)."""
    if name not in FILES:
        raise KeyError(f"{name}: not one of {sorted(FILES)}")
    pkg, release, file = FILES[name]
    p = CACHE / pkg / file
    if not p.exists():
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(f"{MIRROR}{pkg}/{release}/data/{file}"))
    return p


def fetch_all() -> Path:
    for name in FILES:
        path(name)
    return CACHE


def names() -> list[str]:
    return sorted(FILES, key=str.lower)


def read(name: str) -> pd.DataFrame:
    """One data set (see the module's docstring)."""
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


# ---- CSV copies for the Stata reference runs --------------------------------

CSV_SETS = ["npext", "nporg", "Raotbl3", "UKpppuip", "denmark", "Canada", "UKconinc"]


def csv_path(name: str) -> Path:
    return CACHE / "csv" / f"{name}.csv"


def sim_path(name: str) -> Path:
    """Where a chapter script writes simulated draws that a do-file reads."""
    p = CACHE / "sim" / f"{name}.csv"
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


def write_csv() -> Path:
    """CSV copies (``<cache>/csv/<name>.csv``, 17 significant digits) of the
    data sets the do-files use. Column names lose their dots (``gnp.r`` ->
    ``gnp_r``); ``obs`` numbers the rows from 1."""
    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    for name in CSV_SETS:
        d = read(name).reset_index(drop=True)
        d = d.drop(columns=[c for c in d.columns if d[c].dtype.name == "category"])
        d.columns = [c.replace(".", "_") for c in d.columns]
        d.insert(0, "obs", range(1, len(d) + 1))
        d.to_csv(csv_path(name), index=False, float_format="%.17g")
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
