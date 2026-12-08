"""Load the data of Tsay and Chen, *Nonlinear Time Series Analysis* (Wiley, 2018).

The authors publish the data of each chapter as one zip file on the book's
page at Chicago Booth
(https://faculty.chicagobooth.edu/ruey-s-tsay/research/nonlinear-time-series-analysis).
This module downloads the eight zip files once into ``~/.cache/nts-data``
(override with ``NTS_CACHE``) and unpacks chapter N into ``<cache>/chN/``.
Chapter 6's file is large (23 MB zipped, 105 MB unpacked: two years of daily
stock returns).

``read("GDPC1")`` reads a file the way the book's R commands do
(``read.table(..., header=T)`` for text files, ``read.csv`` for CSV);
``scan(name)`` returns the numbers of a file as R's ``scan()`` does.
``w-coilwti`` differs between Chapters 1 and 4: ask for ``ch1/w-coilwti`` or
``ch4/w-coilwti``. The book's R functions are in the CRAN package NTS, which
holds no data. ``python nts_data.py`` downloads everything and lists the data
sets.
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

BASE = "https://faculty.chicagobooth.edu/-/media/faculty/ruey-s-tsay/teaching/nts/"
CHAPTERS = range(1, 9)
CACHE = Path(os.environ.get("NTS_CACHE", Path.home() / ".cache" / "nts-data"))


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=900) as r:
                return r.read()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def fetch_all() -> Path:
    """Download each chapter's zip file once and unpack it into ``<cache>/chN/``."""
    for ch in CHAPTERS:
        folder = CACHE / f"ch{ch}"
        if (folder / ".done").exists():
            continue
        folder.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(io.BytesIO(_download(f"{BASE}data-ch{ch}.zip"))) as zf:
            for info in zf.infolist():
                name = Path(info.filename).name
                if not info.is_dir() and name and not name.startswith("."):
                    (folder / name).write_bytes(zf.read(info))
        (folder / ".done").touch()
    return CACHE


def _files() -> dict[str, list[Path]]:
    """File stem -> the chapter copies of that file."""
    fetch_all()
    out: dict[str, list[Path]] = {}
    for ch in CHAPTERS:
        for p in sorted((CACHE / f"ch{ch}").iterdir()):
            if not p.name.startswith("."):
                out.setdefault(p.stem, []).append(p)
    return out


def names() -> list[str]:
    """Every data file, by name without extension. A file that two chapters
    ship with different contents is listed once per chapter, as ``chN/name``."""
    out = []
    for stem, copies in _files().items():
        if len({p.read_bytes() for p in copies}) == 1:
            out.append(stem)
        else:
            out += [f"{p.parent.name}/{stem}" for p in copies]
    return sorted(out, key=str.lower)


def path(name: str) -> Path:
    """The raw file of a data set (``name`` or ``chN/name``)."""
    chapter, _, stem = name.rpartition("/")
    copies = _files().get(stem)
    if not copies:
        raise KeyError(f"{name}: no such data file")
    if chapter:
        copies = [p for p in copies if p.parent.name == chapter]
        if not copies:
            raise KeyError(f"{name}: not in {chapter}")
    elif len({p.read_bytes() for p in copies}) > 1:
        raise KeyError(f"{name}: the chapters ship different versions; "
                       f"ask for one of {[f'{p.parent.name}/{stem}' for p in copies]}")
    return copies[0]


def _numeric(token: str) -> bool:
    try:
        float(token)
        return True
    except ValueError:
        return False


def read(name: str, header: bool | None = None) -> pd.DataFrame:
    """A data file as R reads it: ``.csv`` like ``read.csv``; text files like
    ``read.table`` (whitespace-separated, ``#`` starts a comment). ``header``
    defaults to True when the first line holds a word that is not a number;
    without a header the columns are ``V1``, ``V2``, ... as in R. A header
    one field shorter than the rows makes the first column the row names."""
    p = path(name)
    if p.suffix.lower() == ".csv":
        return pd.read_csv(p)
    first = ""
    with open(p, encoding="latin-1") as f:
        for line in f:
            if line.strip() and not line.lstrip().startswith("#"):
                first = line
                break
    if header is None:
        header = not all(_numeric(t) for t in first.split())
    d = pd.read_csv(p, sep=r"\s+", header=0 if header else None, comment="#",
                    engine="python", encoding="latin-1")
    if not header:
        d.columns = [f"V{j + 1}" for j in range(d.shape[1])]
    return d


def scan(name: str) -> np.ndarray:
    """All numbers of a text file in reading order, as R's ``scan()`` returns them."""
    return np.array(path(name).read_text(encoding="latin-1").split(), dtype=float)


def _shape(x) -> str:
    if isinstance(x, pd.DataFrame):
        return f"{x.shape[0]} x {x.shape[1]}"
    return f"{type(x).__name__} of {len(x)}"


CSV = CACHE / "csv"

# Series the chapter scripts use, as the Stata reference runs read them:
# name of the CSV copy -> (data set, column or None for scan()).
SERIES = {
    "unrate": ("q-unrate", None),
    "copper": ("copper1800t1996", None),
    "precip": ("m-precipitationLondon", None),
    "adip": ("m-adip", None),
    "pm25": ("d-Shanghai-1317", None),
    "spy": ("SPY0717", "rtn"),
}
TABLES = ["GDPC1", "INDPRO", "aa-3rv", "q-unempdur", "SN_y_tot_V2.0", "m-gmsp6708",
          "m-riskfree3m-6708", "w-gasoil-pc", "ch4/w-coilwti", "taq-wba-cpch-feb06-2017",
          "FF_example"]


def sp500() -> pd.DataFrame:
    """Chapter 7's monthly S&P 500 returns (``SP500.csv`` in the book's code):
    the file's first line is a note, so R's ``read.csv(header=T)`` takes it
    as the header; the third column is the return (360 months, 1987-2016)."""
    d = pd.read_csv(path("sp500"), header=None, skiprows=1, names=["date", "index", "ret"])
    return d


def simulate_ms(seed: int = 51) -> pd.DataFrame:
    """The two-regime switching model of Section 2.3 (``rcommands_ch2.txt``,
    lines 181-210), drawn with NumPy: the book's R draws (``set.seed(51)``)
    cannot be reproduced in Python, so the numbers differ from the book's."""
    rng = np.random.default_rng(seed)
    n = 300
    st = np.repeat([1, 2, 1, 2, 1, 2, 1, 2, 1], [51, 20, 30, 30, 70, 10, 50, 20, 20])
    z = rng.uniform(size=n + 1)
    a = rng.standard_normal(n + 1)
    x = [a[0]]
    for i in range(1, n + 1):
        if st[i] == 1:
            x.append(2.0 + 0.8 * x[i - 1] + 1.5 * a[i])
        else:
            x.append(-2.0 + 0.6 * z[i] - 0.8 * x[i - 1] + a[i])
    return pd.DataFrame({"xt": np.array(x[1:]), "zt": z[1:], "st": st[1:]})


def write_csv() -> None:
    """CSV copies for the Stata reference runs (``<cache>/csv/``): the
    series above, the tables (lower-case column names; ``-``, ``.`` and
    ``/`` in names become ``_``), Chapter 7's S&P 500 returns and the
    simulated data."""
    CSV.mkdir(parents=True, exist_ok=True)
    for out, (name, col) in SERIES.items():
        x = scan(name) if col is None else read(name)[col].to_numpy(float)
        pd.DataFrame({out: x}).to_csv(CSV / f"{out}.csv", index=False, float_format="%.17g")
    for name in TABLES:
        d = read(name)
        d.columns = [str(c).lower().replace(".", "_").replace("unnamed: 0", "row") for c in d.columns]
        safe = name.replace("-", "_").replace(".", "_").replace("/", "_")
        d.to_csv(CSV / f"{safe}.csv", index=False, float_format="%.17g")
    sp500().to_csv(CSV / "sp500.csv", index=False, float_format="%.17g")
    simulate_ms().to_csv(CSV / "ms_sim.csv", index=False, float_format="%.17g")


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
