"""Load the data of Zivot, *Introduction to Computational Finance and Financial Econometrics with R*.

The online draft (https://bookdown.org/compfinezbook/introFinRbook/) takes
its data from the author's R package IntroCompFinR (``data(msftDailyPrices)``,
``data(VanguardPrices)``, ...). This module downloads the package's data files
from the author's GitHub repository, github.com/ezivot/introcompfinr, at a
fixed commit, once into ``~/.cache/zcf-data`` (override with ``ZCF_CACHE``).

Data sets (all adjusted closing prices, ``xts``/``zoo`` objects in R):

- ``amznDailyPrices``, ``baDailyPrices``, ``costDailyPrices``, ``jwnDailyPrices``,
  ``msftDailyPrices``, ``sbuxDailyPrices``, ``sp500DailyPrices``: daily prices of
  Amazon, Boeing, Costco, Nordstrom, Microsoft, Starbucks and the S&P 500 index;
- ``VanguardPrices``: monthly prices of six Vanguard mutual funds;
- the same eight with the suffix ``2020``: longer versions, in the package
  but not used by the draft or its Quarto source.

The draft's chapters compute everything else (monthly returns,
``msftMonthlyRetS``, ``siRetS``, ...) from these prices.

``read("msftDailyPrices")`` returns one data set as a pandas DataFrame with a
``DatetimeIndex`` named ``date`` (monthly data are dated the first day of the
month, as R's ``yearmon``). R data files are read with ``rdata``; R is not
needed.

    python zcf_data.py        # download everything once and list the data sets
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import pandas as pd

COMMIT = "b5bf61015a55928f8dd7c9a3e15f70e29348bdf2"
BASE = f"https://raw.githubusercontent.com/ezivot/introcompfinr/{COMMIT}/data/"
STEMS = ["amznDailyPrices", "baDailyPrices", "costDailyPrices", "jwnDailyPrices",
         "msftDailyPrices", "sbuxDailyPrices", "sp500DailyPrices", "VanguardPrices"]
NAMES = STEMS + [f"{s}2020" for s in STEMS]
CACHE = Path(os.environ.get("ZCF_CACHE", Path.home() / ".cache" / "zcf-data"))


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
    """The package's data sets: the draft's eight, then their 2020 versions."""
    return list(NAMES)


def path(name: str) -> Path:
    """The cached ``.rda`` file of one data set, downloaded first if needed."""
    if name not in NAMES:
        raise KeyError(name)
    p = CACHE / f"{name}.rda"
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        tmp = p.with_suffix(".part")
        tmp.write_bytes(_download(f"{BASE}{name}.rda"))
        tmp.replace(p)
    return p


def fetch_all() -> None:
    """Download every data set (once)."""
    for name in NAMES:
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


def read(name: str) -> pd.DataFrame:
    """One data set as a pandas DataFrame of prices, indexed by date."""
    return _rda_frame(path(name))


# --- copies for the Stata reference runs -------------------------------------

#: Bootstrap resamples used by the chapters: name -> (observations, replications, seed).
BOOT = {"msft172": (172, 1000, 123), "five203": (203, 1000, 123)}


def boot_indices(n: int, reps: int, seed: int):
    """Row positions (0-based) of ``reps`` bootstrap resamples of ``n`` rows.

    They are drawn exactly as ``sp.bootstrap(..., seed=seed)`` draws its
    resamples (``numpy.random.RandomState(seed).choice(n, n)`` once per
    replication), so the Stata reference run can compute its statistics on
    the same resamples.
    """
    import numpy as np

    rng = np.random.RandomState(seed)
    return np.vstack([rng.choice(n, size=n, replace=True) for _ in range(reps)])


def sim_returns(n: int = 60, mu: float = 0.05, sigma: float = 0.10, seed: int = 123):
    """The simulated GWN sample of Chapter 9 (R: ``set.seed(123)``,
    ``mu + rnorm(60, sd=0.10)``), drawn with NumPy: R's draws cannot be
    reproduced in Python, so the numbers differ from the book's."""
    import numpy as np

    return mu + sigma * np.random.RandomState(seed).standard_normal(n)


def write_csv() -> Path:
    """Write the daily prices, the Vanguard prices, the bootstrap resamples
    and the simulated sample of Chapter 9 as CSV files in ``<cache>/csv`` for the do-files in ``stata/``."""
    import numpy as np

    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    for name in STEMS:
        d = read(name)
        d.index = d.index.strftime("%Y-%m-%d")
        d.to_csv(out / f"{name}.csv", float_format="%.17g")
    for name, (n, reps, seed) in BOOT.items():
        np.savetxt(out / f"boot_{name}.csv", boot_indices(n, reps, seed) + 1, fmt="%d", delimiter=",")
    np.savetxt(out / "sim60.csv", sim_returns(), fmt="%.17g", header="ret", comments="")
    return out


if __name__ == "__main__":
    fetch_all()
    print(f"CSV copies for Stata in {write_csv()}")
    for n in names():
        d = read(n)
        print(f"{n:24s} {d.shape[0]:6d} x {d.shape[1]}  {d.index[0]:%Y-%m-%d} .. {d.index[-1]:%Y-%m-%d}")
    print(f"{len(names())} data sets in {CACHE}")
