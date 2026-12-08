"""Load the data of Bauwens, Lubrano and Richard, *Bayesian Inference in
Dynamic Econometric Models* (Oxford University Press, 1999).

Luc Bauwens publishes part of the book's data and GAUSS programs as zip files
on https://perso.uclouvain.be/luc.bauwens/Bayes/bayesian.htm. This module
downloads them once into ``~/.cache/bld-data`` (override with ``BLD_CACHE``)
and unpacks the data files into ``<cache>/files``.

``read(name)`` returns a pandas DataFrame, read the way the GAUSS programs
read the file (``load x[r,c] = file``: numbers in row order, other text
ignored):

==================== =====================================================
``wd``               Ch. 7.2.4, end-use electricity demand, working days
                     (``WD.ASC``, 282 x 20; ``CDAH.G`` selects and orders
                     the columns, ``v1`` ... ``v20`` here)
``excusdgm``         Ch. 7.3, USD/DM exchange rate (``EXCUSDGM.DAT``):
                     ``d_rate`` is the first difference of ``rate``;
                     ``time`` = 1960 + (i-1)/12 as in ``ARCH.PRG``
``france_consumption`` Ch. 8.5.1, quarterly 1946Q1-1991Q4: ``c`` real
                     consumption, ``rd`` nominal disposable income, ``pc``
                     its deflator (-9999.99 in the files = missing)
``fig5c8``           Ch. 8.5.2, ``date``, annual differences of US GNP and
                     IPI, 1961Q1-1994Q1 (Figure 8.5)
``usargdp``          US real GDP, quarterly 1960Q1-1994Q1
``usaipi``           US industrial production, monthly 1960M1-1994M3
``money_demand``     Ch. 5 and 9.3.5.1, Belgian money demand: ``money``,
                     ``gnp``, ``cpi``, ``ir`` (30 annual observations, as
                     the programs load them)
``imports``          Ch. 9.3.5.2, Belgian import demand and prices
                     (``DATA.FMT``, 81 quarters): ``im``, ``pdo``, ``yy``,
                     ``exr``, ``pmu`` and the seasonal dummies ``q1``-``q3``,
                     named as in ``CRES.PRG``
==================== =====================================================

``random_numbers(name)`` returns the uniform, normal and chi-square draws
that a sampler of the port consumes (NumPy, fixed seed), so that the Stata
reference reads the same random numbers and reproduces the draws exactly.

``python bld_data.py`` downloads everything, lists the data sets and writes
CSV copies (``<cache>/csv``, the random numbers as ``rand_<name>.csv``) that
the Stata do-files in ``stata/`` read.
"""

from __future__ import annotations

import io
import os
import re
import time
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

BASE = "https://perso.uclouvain.be/luc.bauwens/Bayes/"
ZIPS = ["Ch7CDA.zip", "Ch7ARCH.zip", "Ch8.zip", "Ch9Money.ZIP", "Ch9Imports.ZIP"]
CACHE = Path(os.environ.get("BLD_CACHE") or Path.home() / ".cache" / "bld-data")
FILES = CACHE / "files"

# data files kept from the archives (upper-cased names)
DATA_FILES = {"WD.ASC", "EXCUSDGM.DAT", "C.DAT", "RD.DAT", "PC.DAT", "FIG5C8.DAT",
              "USARGDP.DAT", "USAIPI.DAT", "MONEY.DAT", "GNP.DAT", "CPI.DAT", "IR.DAT",
              "DATA.FMT"}

NUMBER = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)([eEdD][-+]?\d+)?$")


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


def fetch_all() -> None:
    """Download the archives and unpack their data files (once)."""
    FILES.mkdir(parents=True, exist_ok=True)
    for z in ZIPS:
        marker = FILES / f".{z}"
        if marker.exists():
            continue
        with zipfile.ZipFile(io.BytesIO(_download(BASE + z))) as zf:
            for info in zf.infolist():
                name = Path(info.filename).name.upper()
                if name in DATA_FILES and not info.is_dir():
                    (FILES / name).write_bytes(zf.read(info))
        marker.touch()


def path(file: str) -> Path:
    """The cached copy of one of the authors' data files, e.g. ``path("WD.ASC")``."""
    p = FILES / file.upper()
    if not p.exists():
        fetch_all()
    return p


def _numbers(file: str) -> np.ndarray:
    """Every number in a file, in order (GAUSS ``load`` skips other text)."""
    tokens = path(file).read_bytes().decode("latin-1").split()
    return np.array([float(t.replace("D", "E").replace("d", "e"))
                     for t in tokens if NUMBER.match(t)])


def _matrix(file: str, rows: int, cols: int) -> np.ndarray:
    x = _numbers(file)
    if x.size < rows * cols:
        raise ValueError(f"{file}: {x.size} numbers, expected {rows * cols}")
    return x[: rows * cols].reshape(rows, cols)


def _quarters(start: str, n: int) -> pd.PeriodIndex:
    return pd.period_range(start, periods=n, freq="Q")


def names() -> list[str]:
    return ["wd", "excusdgm", "france_consumption", "fig5c8", "usargdp", "usaipi",
            "money_demand", "imports"]


def read(name: str) -> pd.DataFrame:
    if name == "wd":
        return pd.DataFrame(_matrix("WD.ASC", 282, 20), columns=[f"v{j}" for j in range(1, 21)])
    if name == "excusdgm":
        d = pd.DataFrame(_matrix("EXCUSDGM.DAT", 378, 2), columns=["d_rate", "rate"])
        d.insert(0, "time", 1960 + np.arange(len(d)) / 12)
        return d
    if name == "france_consumption":
        d = pd.DataFrame({v: _matrix(f"{v.upper()}.DAT", 184, 1)[:, 0] for v in ("c", "rd", "pc")})
        d = d.mask(d <= -9999)
        d.insert(0, "quarter", _quarters("1946Q1", 184).astype(str))
        return d
    if name == "fig5c8":
        return pd.DataFrame(_matrix("FIG5C8.DAT", 133, 3), columns=["date", "d4_gnp", "d4_ipi"])
    if name == "usargdp":
        x = _matrix("USARGDP.DAT", 137, 1)[:, 0]
        return pd.DataFrame({"quarter": _quarters("1960Q1", 137).astype(str), "gdp": x})
    if name == "usaipi":
        x = _matrix("USAIPI.DAT", 411, 1)[:, 0]
        months = pd.period_range("1960-01", periods=411, freq="M").astype(str)
        return pd.DataFrame({"month": months, "ipi": x})
    if name == "money_demand":
        return pd.DataFrame({v: _matrix(f"{v.upper()}.DAT", 30, 1)[:, 0]
                             for v in ("money", "gnp", "cpi", "ir")})
    if name == "imports":
        # CRES.PRG: load x[] = data.fmt; y = reshape(x,8,81); z = y'
        z = _matrix("DATA.FMT", 8, 81).T
        return pd.DataFrame(z, columns=["im", "pdo", "yy", "exr", "pmu", "q1", "q2", "q3"])
    raise KeyError(f"{name!r}: not a data set; see names()")


RANDOM = {
    # CDAH.G: 2000 accepted draws of (beta, gamma); about 36,000 attempts.
    # u: uniform for gamma (one per accepted draw), c: chi-square(263),
    # z1..z19: standard normals (one row per attempt).
    "cda": dict(seed=13579, rows=45000, uniforms=1, df=263, normals=19),
    # Imports CVAR.PRG: griddy-Gibbs, 10,050 sweeps over 8 parameters,
    # u1..u8: one uniform per parameter and sweep.
    "imports": dict(seed=1999, rows=10050, uniforms=8),
}


def random_numbers(name: str) -> pd.DataFrame:
    """The random numbers of a sampler (see ``RANDOM``), one row per attempt or sweep."""
    spec = RANDOM[name]
    rng = np.random.default_rng(spec["seed"])
    n, nu = spec["rows"], spec["uniforms"]
    u = rng.uniform(size=n if nu == 1 else (n, nu))
    out = {"u": u} if nu == 1 else {f"u{j + 1}": u[:, j] for j in range(nu)}
    if "df" in spec:
        out["c"] = rng.chisquare(spec["df"], size=n)
    if "normals" in spec:
        z = rng.standard_normal((n, spec["normals"]))
        out.update({f"z{j + 1}": z[:, j] for j in range(spec["normals"])})
    return pd.DataFrame(out)


def write_csv() -> Path:
    """Write every data set as ``<cache>/csv/<name>.csv`` for the Stata do-files."""
    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    for n in names():
        read(n).to_csv(out / f"{n}.csv", index=False, float_format="%.17g")
    for n in RANDOM:
        random_numbers(n).to_csv(out / f"rand_{n}.csv", index=False, float_format="%.17g")
    return out


if __name__ == "__main__":
    fetch_all()
    for n in names():
        print(f"{n:20s} {read(n).shape}")
    print(f"CSV copies for Stata in {write_csv()}")
    print(f"data in {CACHE}")
